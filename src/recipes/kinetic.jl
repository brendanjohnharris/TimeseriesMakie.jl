using LinearAlgebra

"""
    kinetic(x, y; kwargs...)

Plots a line with a varying width.

## Key attributes

`linewidth` = `:curv`: the width profile along the line, one value per point.

- `:curv` - as wide as the curve has room for. Crowded stretches draw narrow, so a fast
  passage stays legible beside a slow one; open stretches draw at the full width
- `:x`, `:y` - from that coordinate, mapped onto `widthrange`
- `<: Number` - constant

`basewidth` = `@inherit linewidth`: the width everything else is scaled against, in pixels.

`widthrange` = `automatic`: the narrowest and widest the stroke may draw, in pixels;
`(0.25, 7) .* basewidth` by default.

`linewidthscale` = `1`: Scale factor for the line width.

## Crowding

`:curv` measures, at each point, the radius of the largest disc tangent to the curve holding no
other part of it: for a circle of radius `R` that is `R`, and for two strands `d` apart it is
`d/2`. A tight turn and a near miss are one quantity, of how much room there is, and the stroke
has only to fit inside it. Because the room is measured in pixels, the widths respond to zoom:
magnify a dense passage and the stroke fattens as its structure becomes resolvable.

Two corrections join that measurement, because the disc test sees only the sampled vertices. A
segment carrying no vertex is invisible to it, so a strand can pass within a pixel unmeasured
([`farroom`](@ref)); and a feature that doubles back inside a few stroke widths -- a one-sample
spike is the extreme -- has no room at all whatever the vertices say ([`nearroom`](@ref)). Both
return a room, so all three pass through the same encoding. Before the taper,
the width is bounded below by 1/8 px (or the upper width limit if smaller), so a
near-coincidence cannot erase the stroke.

`crowding` = `0.5`: the fraction of that room the stroke fills. `1` lets two neighbouring
strands just touch, leaving no visible gap. It also fixes the room at which the stroke reaches
its full width, `maximum(widthrange) / 2crowding`.

`searchradius` = `automatic`: how far the measurement looks, in pixels. Defaults to that same
room, since looking further costs time and rarely changes the width.

`gamma` = `1`: contrast between the two ends, `>= 1`. Applied after the taper and pivoted at the
widest width, so the ceiling is a fixed point and the stroke only ever narrows. Raise it where a
curve's room varies too little for the width to read; it cannot be lowered, because below `1` the
stroke would widen past the room measured for it.

`taper` = `0.02`: the largest relative change in width per pixel travelled along the curve. The
change slows to zero as the stroke reaches its full width, so a taper has no visible corner. It
also sets how far a narrow spot spreads into its surroundings, and the two cannot be separated:
lower it to flatten the width across an oscillation, raise it to keep isolated thin loops at
their full width. It bounds the contrast between two points as well, at
`exp(taper * arc distance)`, raised to the power `gamma`.

`geometry` = `:auto`: how the stroke is drawn. Read once at construction; changing it later has
no effect.

- `:auto` - `:lines` on GLMakie and WGLMakie, `:mesh` on every other backend
- `:mesh` - a stroke built in pixel space. Continuous taper, uniform transparency and a width
  isotropic in pixels on any axis, on every backend; caps and joins are always round. A uniform
  colour draws as a single filled outline, which CairoMakie anti-aliases; a per-point colour
  needs triangles, which CairoMakie before 0.15.16 leaves with hard edges
- `:lines` - a single `lines` carrying one width per point. Renders as `:mesh` does on GLMakie
  and WGLMakie, which stroke a varying width natively; CairoMakie cannot, and errors
- `:segments` - a `linesegments` with one width per segment, hiding the joints behind `linecap`.
  Works everywhere, but the width steps between segments and translucent colours bead at the
  joints

_Other attributes are shared with `Makie.Lines`._
"""
@recipe Kinetic (x,) begin
    cycle = :color
    color = @inherit linecolor
    linewidth = :curv
    linewidthscale = 1
    linecap = :round
    """The width this recipe scales against, in pixels. Inherited from the theme's `linewidth`,
    so a theme with heavier lines gets a heavier stroke here without further tuning."""
    basewidth = @inherit linewidth
    """The narrowest and widest the stroke may draw, in pixels. `automatic` is
    `(0.25, 7) .* basewidth`. The upper end is close to the default before 0.3.2, `(1, 11)`, under
    Makie's own theme. The lower end is a clamp, not a measurement, so on a curve packed tighter than it
    the stroke is still drawn wider than its room; it is set low enough that ordinary data does not
    reach it, and it should be lowered further for data that does."""
    widthrange = automatic
    """Fraction of the available room a `:curv` stroke fills. `1` lets two neighbouring strands
    just touch, leaving no visible gap between them."""
    crowding = 0.5
    """How far the `:curv` measurement looks for room, in pixels. `automatic` is
    `maximum(widthrange) / 2crowding`, which is exactly the room at which the stroke reaches its
    full width: searching further costs time and rarely changes the width, searching less puts the full
    width out of reach."""
    searchradius = automatic
    """Contrast between the two ends of a `:curv` stroke; must be `>= 1`. Applied after the taper
    and pivoted at the widest width, so the ceiling is a fixed point and the stroke can only ever
    narrow. Raise it where a curve's room varies too little for the width to read."""
    gamma = 1
    "Largest relative change in a `:curv` width per pixel travelled along the curve."
    taper = 0.02
    """How the stroke is drawn; see the docstring. Read once at construction."""
    geometry = :auto

    get_drop_attrs(Lines, [:cycle, :color, :linewidth, :linecap])...
end
Makie.conversion_trait(::Type{<:Kinetic}) = Makie.PointBased()

function interleave(x)
    # Create segments as pairs of consecutive points
    segments = Vector{eltype(x)}()
    if length(x) == 1
        push!(segments, x[1])
        push!(segments, x[1])
    else
        for i in 1:(length(x) - 1)
            push!(segments, x[i])
            push!(segments, x[i + 1])
        end
    end
    return segments
end

# map a profile onto `widthrange`. A constant profile lands mid-range (see `minmax`), so a
# straight line draws at a uniform width instead of vanishing behind `NaN`.
towidths(l, (lo, hi)) = minmax(l) .* (hi - lo) .+ lo

# Strands closer than this are one line, up to the rounding of their pixel coordinates. Keep it far
# below a pixel: the flanks of a narrow spike in a long recording are this alike, and must stay thin.
normaltol(x, y) = clamp(2eps(float(max(abs(x), abs(y)))), 1 / 4096, 1 / 64)

"""
    ballradius(X, Y, cap)

Radius of the largest disc tangent to the curve at each point that contains no other part of it,
in the pixel coordinates `X`, `Y`, saturating at `cap`.

For a circle of radius `R` this returns `R`; for two strands `d` apart it returns `d/2`. A tight
turn and a near miss are therefore one measurement, of how much room the curve has, and the
stroke has only to fit inside it. The disc tangent at `Pᵢ` on the normal side, centred
`Pᵢ + r nᵢ`, contains `Pⱼ` exactly when `|d|² < 2r (d·nᵢ)` with `d = Pⱼ - Pᵢ`.

No arc-length exclusion is needed: an arc-neighbour of a smooth curve gives `|d|²/(2 d·nᵢ) →`
the osculating radius by itself, so curvature is the limit of the same formula rather than a
separate case. Only points within `2cap` can bind the result, so they are bucketed into cells of
that size and only the neighbouring nine are scanned, giving expected `O(n)`.
"""
function ballradius(X, Y, cap, directions = nothing)
    n = length(X)
    out = fill(float(cap), n)
    n < 3 && return out
    ok = isfinite.(X) .& isfinite.(Y)
    nx, ny = isnothing(directions) ? normals(X, Y) : directions
    cell = 2cap
    key(i) = (floor(Int, X[i] / cell), floor(Int, Y[i] / cell))
    buckets = Dict{Tuple{Int, Int}, Vector{Int}}()
    empty = Int[]
    for i in 1:n
        ok[i] && push!(get!(Vector{Int}, buckets, key(i)), i)
    end
    for i in 1:n
        (ok[i] && isfinite(nx[i])) || continue
        cx, cy = key(i)
        tol = normaltol(X[i], Y[i])
        rp = rm = float(cap)
        for ox in -1:1, oy in -1:1
            for j in get(buckets, (cx + ox, cy + oy), empty)
                dx, dy = X[j] - X[i], Y[j] - Y[i]
                s2 = dx * dx + dy * dy
                s2 < 1.0f-12 && continue
                proj = dx * nx[i] + dy * ny[i]
                if proj > tol
                    rp = min(rp, s2 / (2proj))
                elseif proj < -tol
                    rm = min(rm, s2 / (-2proj))
                end
            end
        end
        out[i] = min(rp, rm)
    end
    return out
end

# Soft minimum of `b` over a disc of radius `ρ`. Space is the right domain for this: a disc
# around one strand of a dense oscillation holds its neighbours, while a disc around the middle
# of a long thin loop holds only the loop's own two sides, though along the arc the two look
# identical. `p`-norm rather than a true minimum, which would step.
function spatialmin(X, Y, b, ρ; p = 4)
    n = length(X)
    out = collect(float.(b))
    ok = isfinite.(X) .& isfinite.(Y)
    buckets = Dict{Tuple{Int, Int}, Vector{Int}}()
    empty = Int[]
    key(i) = (floor(Int, X[i] / ρ), floor(Int, Y[i] / ρ))
    for i in 1:n
        ok[i] && push!(get!(Vector{Int}, buckets, key(i)), i)
    end
    for i in 1:n
        ok[i] || continue
        cx, cy = key(i)
        acc = 0.0
        cnt = 0
        for ox in -1:1, oy in -1:1
            for j in get(buckets, (cx + ox, cy + oy), empty)
                (X[i] - X[j])^2 + (Y[i] - Y[j])^2 > ρ^2 && continue
                acc += b[j]^-p
                cnt += 1
            end
        end
        cnt > 0 && (out[i] = (acc / cnt)^(-1 / p))
    end
    return out
end

# Lower envelope of cones, w(s) = min over t of b(t) + L|s - t|, in two passes. Everywhere at or
# below `b`, so the stroke always fits, and never steeper than `L`, so no transition is sharp.
# Averaging is the wrong tool here: a rolling mean can push the width above `b`, it is a box
# filter, and it runs over sample index rather than arc length.
function slopelimit(b, s, L)
    n = length(b)
    w = collect(float.(b))
    for i in 2:n
        w[i] = min(w[i], w[i - 1] + L * (s[i] - s[i - 1]))
    end
    for i in (n - 1):-1:1
        w[i] = min(w[i], w[i + 1] + L * (s[i + 1] - s[i]))
    end
    return w
end

# Where a run starts or ends on another pass of the curve, it takes the width of that pass, or the
# stroke would step there. `reach` excludes the run's own first pixels.
function shareends!(v, P, runs, s, reach)
    for (run, closed) in runs, i in (first(run), last(run))
        closed && continue
        p = P[i]
        for j in 2:length(P)
            a, b = P[j - 1], P[j]
            all(min.(a, b) .< p .+ 1) && all(max.(a, b) .> p .- 1) || continue # also skips gaps
            j in run && min(abs(s[j] - s[i]), abs(s[j - 1] - s[i])) < reach && continue
            d = b - a
            t = iszero(d) ? 0.0 : clamp(dot(p - a, d) / dot(d, d), 0, 1)
            norm(a + t * d - p) < 1 && (v[i] = min(v[i], v[j - 1] + t * (v[j] - v[j - 1])))
        end
    end
    return v
end

# Gaussian in arc length, rounding the corners where cones meet. `σ` is in pixels, so uneven
# sampling does not change the amount of smoothing.
function gsmooth(v, s, σ)
    n = length(v)
    out = similar(float.(v))
    lo = 1
    for i in 1:n
        while s[i] - s[lo] > 3σ
            lo += 1
        end
        hi = i
        while hi < n && s[hi + 1] - s[i] < 3σ
            hi += 1
        end
        num = den = 0.0
        for j in lo:hi
            k = exp(-((s[j] - s[i]) / σ)^2 / 2)
            num += k * v[j]
            den += k
        end
        out[i] = den > 0 ? num / den : v[i]
    end
    return out
end

"""
    densify(P, delta)

`P` with every segment subdivided so no piece is longer than `delta` pixels, original vertices
kept. A non-finite segment is left alone, so a `NaN` break survives as a break.
"""
function densify(P::AbstractVector{<:Point2}, delta)
    Q = [P[1]]
    owner = [0]                  # which original segment each point lies on; 0 for the first vertex
    for i in 2:length(P)
        a, b = P[i - 1], P[i]
        d = norm(b - a)
        k = (isfinite(d) && d > delta) ? ceil(Int, d / delta) : 1
        if k == 1
            push!(Q, b)          # `a + (b - a) * 1` is `b` exactly, but `NaN` when `a` is NaN
            push!(owner, i - 1)
        else
            for j in 1:k
                push!(Q, a + (b - a) * (j / k))
                push!(owner, i - 1)
            end
        end
    end
    return Q, owner
end

# arc length, with a non-finite step contributing nothing so a `NaN` break cannot poison it
function arclength(P::AbstractVector{<:Point2})
    return vcat(
        0.0, cumsum(
            [
                (d = norm(P[i + 1] - P[i]); isfinite(d) ? d : 0.0)
                    for i in 1:(length(P) - 1)
            ]
        )
    )
end

# A gap ends an arc, but the two runs can still crowd one another.
function finiteruns(X, Y)
    runs = Tuple{UnitRange{Int}, Bool}[]
    a = 1
    for i in 1:(length(X) + 1)
        if i > length(X) || !isfinite(X[i]) || !isfinite(Y[i])
            b = i - 1
            if a <= b
                # Float32 angles can leave a small gap at the seam.
                closed = b > a + 1 && hypot(X[b] - X[a], Y[b] - Y[a]) < 1.0e-3
                push!(runs, (a:b, closed))
            end
            a = i + 1
        end
    end
    return runs
end

# Unit normals from the original sampling, cyclic at the seam of a closed run.
function normals(X, Y, runs = finiteruns(X, Y))
    n = length(X)
    c(v) = [v[clamp(i, 2, n - 1) + 1] - v[clamp(i, 2, n - 1) - 1] for i in 1:n]
    tx, ty = c(X), c(Y)
    for (run, closed) in runs
        length(run) < 3 && continue
        a, b = first(run), last(run)
        if closed
            tx[a] = tx[b] = X[a + 1] - X[b - 1]
            ty[a] = ty[b] = Y[a + 1] - Y[b - 1]
            continue
        end
        for (i, step) in ((a, 1), (b, -1))
            u = Vec2(X[i + step] - X[i], Y[i + step] - Y[i])
            v = Vec2(tx[i], ty[i]) * step
            # On a smooth return use the tangent of the three-point circle at the end itself.
            norm(2u - v) < min(norm(u), norm(v - u)) || continue
            if any(j -> abs(j - i) > 3 && (X[j] - X[i])^2 + (Y[j] - Y[i])^2 < 9dot(u, u), run)
                tx[i], ty[i] = u * (dot(v, v) / dot(u, u)) - v
            end
        end
    end
    L = max.(hypot.(tx, ty), eps())
    return -ty ./ L, tx ./ L
end

# A binary tree of bounding boxes over consecutive segments. Leaf j owns the
# samples up to and including P[j], also for the first point after a gap.
function segmentbounds(P)
    m = nextpow(2, length(P))
    lo = fill(Point2d(Inf, Inf), 2m)
    hi = fill(Point2d(-Inf, -Inf), 2m)
    for j in eachindex(P)
        b = P[j]
        all(isfinite, b) || continue
        a = j > 1 && all(isfinite, P[j - 1]) ? P[j - 1] : b
        lo[m + j - 1] = min.(a, b)
        hi[m + j - 1] = max.(a, b)
    end
    for k in (m - 1):-1:1
        lo[k] = min.(lo[2k], lo[2k + 1])
        hi[k] = max.(hi[2k], hi[2k + 1])
    end
    return lo, hi
end

# How far the path turns at each vertex, in radians; `Inf` where it turns by 45° or more.
function turns(P)
    out = zeros(length(P))
    for i in 2:(length(P) - 1)
        u, v = P[i] - P[i - 1], P[i + 1] - P[i]
        c, d = abs(cross(u, v)), dot(u, v)
        isfinite(d) && (out[i] = c < d ? atan(c, d) : Inf)
    end
    return out
end

function segmentroom(p, normal, a, b, r, stop, lower, upper, invdiameter, turn)
    # Project the 2r search interval onto the sample indices of densify(P, 1).
    v = b - a
    d = norm(v)
    if isfinite(d) && d > 1
        n = ceil(Int, d)
        delta = Point2d(v)
        t = dot(Point2d(p) - a, delta) / dot(delta, delta)
        # A chord of length d cuts about d²/(8R) inside the tangent circle.
        residual(u) = abs(dot(u, normal) - invdiameter * dot(u, u))
        overlap = 0 <= t <= 1 && all(lower .< max.(a, b)) && all(min.(a, b) .< upper)
        tol = overlap ? clamp(abs(invdiameter) * d^2 / 4, 1 / 64, 0.5) : 4normaltol(p...)
        # Near an inflection that circle is flat, so the turn per step gives the error: about d * turn / 8.
        same = isfinite(turn) && abs(dot(v, normal)) <= d * turn && abs(cross(p - a, v)) <= d * min(0.5, d * turn / 4)
        if same || residual(a - p) <= tol && residual(b - p) <= tol
            lo = hi = n
        else
            radius = 2r / d
            lo = max(1, floor(Int, n * (t - radius)))
            hi = min(n, ceil(Int, n * (t + radius)))
        end
    else
        lo = hi = n = 1
    end
    for j in lo:hi
        q = n == 1 ? b : oftype(b, a + v * (j / n))
        dx, dy = q - p
        s2 = dx * dx + dy * dy
        s2 < 1.0e-12 && continue
        proj = abs(dx * normal[1] + dy * normal[2])
        proj > normaltol(p...) || continue
        r = min(r, s2 / (2proj))
        r <= stop && break
    end
    return r
end

"""
    farroom(P, cap)

Room lost to a part of the curve that is distant along the arc but close in space, saturating at
`cap`.

[`ballradius`](@ref) tests only against the sampled vertices, so a long segment carrying no
vertex is invisible to it: two strands can pass within a pixel and neither will measure the
other. This tests samples at most one pixel apart on each segment, excluding the two segments
that meet at the point itself. Refining those would drive the measurement to zero, since the
tangent disk at a polyline corner has zero radius in the limit. Where another pass follows
the same arc, only its vertices count, since a chord cuts inside the arc. A chord belongs to
such a pass if it lies within its own sampling error, at most half a pixel, of the local tangent
circle, or of the point itself where the path turns smoothly.

Excluding by segment rather than by arc distance matters wherever the sampling is uneven. A
threshold in arc length is set by the point's own segment, so a single long segment widens the
exclusion until it swallows the opposite flank of a narrow spike -- the one thing that should have
bound the stroke -- and the spike then draws at full width.

Segment indices run cyclically on a closed curve. Bounding boxes exclude segments that cannot
touch either tangent disk, so zooming in does not allocate a sample for every offscreen pixel.
"""
function farroom(P::AbstractVector{<:Point2}, cap)
    out = fill(float(cap), length(P))
    length(P) < 3 && return out
    X, Y = first.(P), last.(P)
    runs = finiteruns(X, Y)
    return farroom!(out, P, 0.0, runs, normals(X, Y, runs))
end

function farroom!(out, P, stop, runs, (nx, ny))
    n = length(P)
    lo, hi = segmentbounds(P)
    m = length(lo) ÷ 2
    turn = turns(P)
    for (run, closed) in runs
        a, b = first(run), last(run)
        for i in run
            isfinite(nx[i]) || continue
            p = P[i]
            own = closed && i in (a, b) ? (b - 1, a) : (i - 1, i)
            normal = Vec2(nx[i], ny[i])
            prev, next = P[max(1, own[1])], P[min(n, own[2] + 1)]
            lower, upper = min.(prev, p, next), max.(prev, p, next)
            u = (prev == p ? next : prev) - p
            invdiameter = dot(u, normal) / dot(u, u) # signed 1 / (2R)
            r = out[i]
            k = 1
            while r > stop
                if all(lo[k] .<= p .+ 2r) && all(hi[k] .>= p .- 2r)
                    if k < m
                        k *= 2 # visit the left child
                        continue
                    end
                    j = k - m + 1
                    if !(j - 1 in own)
                        a1 = max(1, j - 1)
                        r = segmentroom(p, normal, P[a1], P[j], r, stop, lower, upper, invdiameter, max(turn[i], turn[a1], turn[j]))
                    end
                end
                while isodd(k) # climb to the next unvisited right sibling
                    k ÷= 2
                end
                k == 0 && break
                k += 1
            end
            out[i] = r
        end
    end
    return out
end

"""
    nearroom(P, win)

Room lost to a sharp reversal within `win` pixels of arc, measured by half the chord over
that window. The window stops at gaps. A short chord alone can span a whole smooth turn
or a retraced line, so it counts only if successive steps turn at least 90° off the line.
This catches a one-sample spike whose two flanks are both excluded by [`farroom`](@ref).
"""
function nearroom(P::AbstractVector{<:Point2}, win, runs = finiteruns(first.(P), last.(P)), s = arclength(P))
    function sharp(j)
        u, v = P[j] - P[j - 1], P[j + 1] - P[j]
        return dot(u, v) <= 0 && abs(cross(u, v)) > normaltol(P[j]...) * max(norm(u), norm(v)) # closer flanks are one line
    end
    room = fill(Float64(win), length(P))
    for (run, _) in runs
        length(run) < 3 && continue
        lo, hi = first(run), last(run)
        for i in run
            a = b = i
            while a > lo && (a == i || s[i] - s[a - 1] <= win)
                a -= 1
            end
            while b < hi && (b == i || s[b + 1] - s[i] <= win)
                b += 1
            end
            d = norm(P[b] - P[a])
            if d < 0.99 * (s[b] - s[a]) && any(sharp, (a + 1):(b - 1))
                room[i] = d / 2
            end
        end
    end
    return room
end

"""
    crowdwidths(P, widthrange, crowding, searchradius, gamma, taper)

One width per point of the pixel-space path `P`, so that the stroke fits the room the curve has.

`ballradius`, `farroom` and `nearroom` between them give that room; `crowding` is the fraction
of it the stroke fills (1 means two neighbouring strands just touch, leaving no visible gap).
The bound is then eroded over a disc, and finally limited to a relative rate of change of `taper` per pixel travelled along the curve,
which falls to zero at full width:
a *relative* limit, because a change from 1 to 2 px reads as strongly as one from 5 to 10 px.
"""
function crowdwidths(
        P::AbstractVector{<:Point2}, (wmin, wmax), crowding, searchradius, gamma, taper
    )
    gamma >= 1 || throw(
        ArgumentError(
            "gamma must be >= 1, got $gamma; below 1 the stroke widens past its measured room"
        )
    )
    n = length(P)
    n < 3 && return fill(float(wmax), n)
    crowding > 0 && searchradius > 0 && wmax > 0 || return fill(float(wmin), n)
    keep = [i == 1 || P[i] != P[i - 1] for i in 1:n]
    if !all(keep) # held samples change neither the tangents nor the smoothing weights
        w = crowdwidths(P[keep], (wmin, wmax), crowding, searchradius, gamma, taper)
        return w[cumsum(keep)]
    end
    X, Y = first.(P), last.(P)
    step = hypot.(diff(X), diff(Y))
    s = vcat(0.0, cumsum(map(d -> isfinite(d) ? d : 0.0, step)))   # a NaN gap must not poison it
    # room at which the stroke reaches its full width; derived, never a parameter, because it
    # duplicates `crowding` exactly
    roomref = wmax / (2crowding)
    runs = finiteruns(X, Y)
    directions = normals(X, Y, runs)
    r = min.(ballradius(X, Y, searchradius, directions), nearroom(P, 3 * searchradius, runs, s))
    if any(>(1), step) # shorter segments add no samples
        farroom!(r, P, wmin / (2crowding), runs, directions)
    end
    b = clamp.(wmax .* clamp.(r ./ roomref, 0, 1), wmin, wmax)
    # A vanishing width would propagate along the entire stroke through the log taper.
    b = max.(spatialmin(X, Y, b, 2 * searchradius), min(wmax, 1 / 8))
    # Limiting this function of the width rather than its logarithm lets the relative rate of change
    # fall from `taper` to 0 at full width: w = wmax * sech(v / 2)^2 solves w' = taper * w * sqrt(1 - w / wmax).
    v = slopelimit(-2acosh.(sqrt.(max.(wmax ./ b, 1))), s, taper)
    v = slopelimit(shareends!(v, P, runs, s, 3wmax), s, taper)
    w = wmax .* sech.(gsmooth(v, s, 4.0) ./ 2) .^ 2
    # Contrast last, pivoted at `wmax`. Before the taper, thinning a peak's surroundings drags the
    # peak down with them and the ceiling is lost; after it, `w == wmax` is a fixed point. And
    # `w <= wmax` with `gamma >= 1` gives `w' <= w`, so the stroke still fits the room measured.
    gamma == 1 || (w = wmax .* (w ./ wmax) .^ gamma)
    return max.(w, wmin)
end

"""
    widthprofile(mode, xy, P, widthrange, crowding, searchradius, gamma, taper)

One width per point, from `mode`: a `Number` for a constant width, `:x` or `:y` for that
coordinate mapped onto `widthrange`, or `:curv` for the room the curve has at each point.

`xy` are the data-space points and `P` the same points in pixels; only `:curv` needs `P`.
"""
function widthprofile(mode, xy, P, widthrange, crowding, searchradius, gamma, taper)
    mode isa Number && return fill(float(mode), length(xy))
    mode === :x && return towidths(first.(xy), widthrange)
    mode === :y && return towidths(last.(xy), widthrange)
    mode === :curv ||
        throw(ArgumentError("linewidth must be :curv, :x, :y or a Number, got $mode"))
    return crowdwidths(P, widthrange, crowding, searchradius, gamma, taper)
end

# one width per `interleave`d endpoint: a segment takes the mean of its two point widths.
# A lone point still gets one (degenerate) segment.
function segmentwidths(w)
    length(w) == 1 && return [w[1], w[1]]
    return repeat((w[1:(end - 1)] .+ w[2:end]) ./ 2, inner = 2)
end

# GLMakie and WGLMakie stroke a varying linewidth natively; no other backend does, so everything
# else falls to the mesh. A recipe cannot ask its parent scene which backend will draw it.
function autogeometry()
    backend = Makie.current_backend()
    return backend isa Module && nameof(backend) in (:GLMakie, :WGLMakie) ? :lines : :mesh
end

"""
    strokemesh(P, w) -> (vertices, faces, source)

Triangle mesh for a variable-width line through the pixel-space points `P`, `w[i]` pixels wide
at `P[i]`. Each segment is a quad tapering linearly between its end widths; a vertex gets a fan
only where the path turns enough to open a visible gap on the outside, and the ends get round
caps. Triangles overdraw rather than being subtracted by a fill rule, so a turn tighter than the
half-width stays solid. `NaN` points break the stroke without a cap. `source[k]` is the index in
`P` that vertex `k` belongs to, for expanding per-point colours.
"""
function strokemesh(P::AbstractVector{<:Point2}, w::AbstractVector)
    Face = Makie.GeometryBasics.GLTriangleFace
    n = length(P)
    V = Point2f[]
    S = Int[]
    F = Face[]
    function tri!(a, b, c, i, j, k)
        m = length(V)
        push!(V, a, b, c)
        push!(S, i, j, k)
        return push!(F, Face(m + 1, m + 2, m + 3))
    end
    rot(v, θ) = Point2f(v[1] * cos(θ) - v[2] * sin(θ), v[1] * sin(θ) + v[2] * cos(θ))
    function dir(a, b) # unit direction; `nothing` for a degenerate or NaN segment
        d = b - a
        nd = norm(d)
        return nd > 1.0f-9 ? d ./ nd : nothing
    end
    function fan!(i, v0, sweep) # wedge of `sweep` rad about P[i], within 0.2 px of the true arc
        step = 2 * acos(clamp(1 - 0.2 / norm(v0), -1, 1))
        k = max(1, ceil(Int, abs(sweep) / step))
        for j in 1:k
            tri!(
                P[i], P[i] + rot(v0, sweep * (j - 1) / k), P[i] + rot(v0, sweep * j / k),
                i, i, i
            )
        end
        return
    end
    n == 0 && return V, F, S
    if n == 1 # a lone point draws as a dot
        fan!(1, Point2f(0, w[1] / 2), Float32(2π))
        return V, F, S
    end
    for i in 1:(n - 1) # segment quads
        u = dir(P[i], P[i + 1])
        isnothing(u) && continue
        m = Point2f(-u[2], u[1])
        a1, b1 = P[i] + m * (w[i] / 2), P[i] - m * (w[i] / 2)
        a2, b2 = P[i + 1] + m * (w[i + 1] / 2), P[i + 1] - m * (w[i + 1] / 2)
        tri!(a1, b1, a2, i, i, i + 1)
        tri!(b1, b2, a2, i, i + 1, i + 1)
    end
    for i in 2:(n - 1) # joins, only where the outer gap would show
        d1 = dir(P[i - 1], P[i])
        d2 = dir(P[i], P[i + 1])
        (isnothing(d1) || isnothing(d2)) && continue
        ang = atan(d1[1] * d2[2] - d1[2] * d2[1], clamp(dot(d1, d2), -1, 1)) # signed turn
        abs(ang) * w[i] / 2 < 0.1 && continue # gap narrower than 0.1 px
        m1 = Point2f(-d1[2], d1[1]) * (w[i] / 2)
        fan!(i, ang > 0 ? -m1 : m1, ang) # outer edge of segment i-1 round to segment i
    end
    for (i, u) in ((1, dir(P[1], P[2])), (n, dir(P[n], P[n - 1]))) # round caps
        isnothing(u) && continue
        fan!(i, Point2f(-u[2], u[1]) * (w[i] / 2), Float32(π))
    end
    return V, F, S
end

"""
    strokeoutline(P, w) -> Vector{Vector{Point2f}}

Closed outlines for a variable-width stroke through the pixel-space points `P`, `w[i]` pixels
wide at `P[i]`. One ring per run of finite points: up one offset, round the far cap, back down
the other, round the near cap, with a fan at each vertex on whichever side the turn opens a gap.

Filled by the nonzero winding rule, a ring that crosses itself fills its union, so a turn
tighter than the half width, or a path that doubles back over itself, stays solid.

This is [`strokemesh`](@ref) without the interior edges, which is what lets CairoMakie before
0.15.16 anti-alias it: it paints a mesh through a Cairo mesh pattern, which is not anti-aliased, while
a filled path is. The cost is that one ring carries one colour.
"""
function strokeoutline(P::AbstractVector{<:Point2}, w::AbstractVector)
    rings = Vector{Point2f}[]
    rot(v, θ) = Point2f(v[1] * cos(θ) - v[2] * sin(θ), v[1] * sin(θ) + v[2] * cos(θ))
    function arc!(out, c, v0, sweep) # within 0.2 px of the true arc, first point excluded
        step = 2 * acos(clamp(1 - 0.2 / max(norm(v0), 1.0e-6), -1, 1))
        k = max(1, ceil(Int, abs(sweep) / step))
        for j in 1:k
            push!(out, Point2f(c + rot(v0, sweep * j / k)))
        end
        return out
    end
    nrm(d) = Point2f(-d[2], d[1])
    finite(p) = isfinite(p[1]) && isfinite(p[2])

    i = 1
    n = length(P)
    while i <= n
        if !finite(P[i])
            i += 1
            continue
        end
        idx = Int[i] # one unbroken run, with consecutive duplicates dropped so every
        j = i + 1    # segment has a direction
        while j <= n && finite(P[j])
            norm(P[j] - P[idx[end]]) > 1.0e-9 && push!(idx, j)
            j += 1
        end
        i = j + 1

        m = length(idx)
        if m == 1 # a lone point draws as a dot
            k = idx[1]
            v0 = Point2f(0, w[k] / 2)
            push!(rings, arc!(Point2f[Point2f(P[k] + v0)], P[k], v0, Float32(2π)))
            continue
        end
        d = [normalize(P[idx[t + 1]] - P[idx[t]]) for t in 1:(m - 1)]
        L = Point2f[]
        R = Point2f[]
        for t in 1:m
            k = idx[t]
            r = w[k] / 2
            if t == 1 || t == m
                mm = nrm(d[t == 1 ? 1 : m - 1]) * r
                push!(L, Point2f(P[k] + mm))
                push!(R, Point2f(P[k] - mm))
            else
                mp, mn = nrm(d[t - 1]) * r, nrm(d[t]) * r
                ang = atan(
                    d[t - 1][1] * d[t][2] - d[t - 1][2] * d[t][1],
                    clamp(dot(d[t - 1], d[t]), -1, 1)
                ) # signed turn
                push!(L, Point2f(P[k] + mp))
                ang < 0 && arc!(L, P[k], mp, ang)  # turning right, so the left side is outer
                push!(L, Point2f(P[k] + mn))
                push!(R, Point2f(P[k] - mp))
                ang > 0 && arc!(R, P[k], -mp, ang) # turning left, so the right side is outer
                push!(R, Point2f(P[k] - mn))
            end
        end
        # rotating a normal by -π/2 gives the tangent, so a -π sweep carries each cap around
        # the end of the stroke rather than back across it
        ring = arc!(copy(L), P[idx[m]], nrm(d[m - 1]) * (w[idx[m]] / 2), -Float32(π))
        append!(ring, reverse(R))
        push!(rings, arc!(ring, P[idx[1]], -nrm(d[1]) * (w[idx[1]] / 2), -Float32(π)))
    end
    return rings
end

function Makie.plot!(plot::Kinetic{<:Tuple{<:Vector{<:Point{2, T}}}}) where {T <: Real}
    # `:curv` measures how much room the curve has in pixels, so it needs the projected points,
    # and it re-fires on zoom: magnify a dense passage and the stroke fattens as it becomes
    # resolvable. Registered for every geometry so the widths mean the same thing in each.
    register_projected_positions!(
        plot, Point2f; input_name = :x,
        output_name = :pixel_points, output_space = :pixel
    )
    # `automatic` resolves against the theme rather than against a hardcoded pixel count, so a
    # theme with heavier lines carries through. `searchradius` follows `widthrange`, since the room
    # worth searching for is exactly the room the widest stroke needs.
    map!(plot.attributes, [:widthrange, :basewidth, :linewidth], :resolved_widthrange) do wr, bw, mode
        mode isa Number && return (Float64(mode), Float64(mode))
        wr === automatic || return Float64.(Tuple(wr)) # one type, so that it can be updated
        bw isa Real || throw(
            ArgumentError(
                "basewidth must be a number, got $(repr(bw)); set `widthrange` explicitly, or " *
                    "`basewidth`, if the theme's `linewidth` is not a pixel count"
            )
        )
        return Float64.((0.25 * bw, 7 * bw))
    end
    map!(
        plot.attributes, [:searchradius, :resolved_widthrange, :crowding], :resolved_searchradius
    ) do sr, wr, crowding
        Float64(sr === automatic ? maximum(wr) / (2crowding) : sr)
    end
    map!(
        plot.attributes,
        [
            :linewidth, :x, :pixel_points, :resolved_widthrange, :crowding,
            :resolved_searchradius, :gamma, :taper, :linewidthscale,
        ],
        :pointwidths
    ) do mode, xy, P, wr, crowding, sr, gamma, taper, lscale
        widthprofile(mode, xy, P, wr, crowding, sr, gamma, taper) .* lscale
    end
    rasterize = pop_rasterize!(plot)
    geometry = plot.geometry[] # read once, like `doband` in spectrumplot
    geometry === :auto && (geometry = autogeometry())

    if geometry === :segments
        map!(segmentwidths, plot.attributes, [:pointwidths], :linewidths)
        map!(interleave, plot.attributes, [:x], :final_x)
        linesegments!(
            plot, plot.attributes, plot.final_x; linewidth = plot.linewidths,
            rasterize
        )
    elseif geometry === :lines
        lines!(plot, plot.attributes, plot.x; linewidth = plot.pointwidths, rasterize)
    elseif geometry === :mesh
        # A single closed outline has no interior edges, so CairoMakie anti-aliases it; before
        # 0.15.16, it paints a mesh through a Cairo mesh pattern, which it does not. One ring carries one
        # colour, though, so a per-point colour still needs the triangles. Read once, like
        # `geometry` above.
        c = plot.color[]
        if c isa AbstractVector && length(c) > 1
            map!(
                plot.attributes, [:pixel_points, :pointwidths, :color],
                [:strokeverts, :strokefaces, :strokecolor]
            ) do P, w, c
                V, F, S = strokemesh(P, w)
                return (V, F, c isa AbstractVector && length(c) == length(P) ? c[S] : c)
            end
            # ! CairoMakie paints a mesh 16384 patches at a time, so a translucent stroke of
            # more than ~8000 points can double-blend at one joint per batch
            mesh!(
                plot, plot.attributes, plot.strokeverts, plot.strokefaces;
                color = plot.strokecolor, space = :pixel, shading = NoShading, rasterize
            )
        else
            map!(strokeoutline, plot.attributes, [:pixel_points, :pointwidths], :strokerings)
            poly!(plot, plot.attributes, plot.strokerings; space = :pixel, strokewidth = 0)
        end
    else
        throw(ArgumentError("geometry must be :auto, :mesh, :lines or :segments, got $geometry"))
    end
    return plot
end

# widths are pixels and the mesh lives in pixel space, so only the points set the limits
Makie.data_limits(plot::Kinetic) = Makie.Rect3d(plot.x[])
function Makie.boundingbox(plot::Kinetic, space::Symbol)
    return Makie.apply_transform_and_model(plot, Makie.data_limits(plot))
end
