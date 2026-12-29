using Test
using TestItems
using TestItemRunner

@run_package_tests

@testsnippet Setup begin
    # Makie wraps errors raised inside a recipe's `map!` in a `ResolveException`, so match on the
    # message rather than the type.
    function throws_with(f, msg)
        try
            f()
            return false
        catch e
            return occursin(msg, sprint(showerror, e))
        end
    end

    using CairoMakie
    import CairoMakie.Makie
    using CairoMakie.Makie.PlotUtils
    using Statistics
    using LinearAlgebra
    using TimeseriesMakie
    using CairoMakie.Makie.Distributions
    using LaTeXStrings
    using Unitful
end

@testitem "Kinetic" setup = [Setup] begin
    x = range(-4π, 4π, length = 10000)
    y = sinc.(x)
    f = Figure()
    ax = Axis(f[1, 1])
    kinetic!(ax, x, y; linewidthscale = 0.5, linewidth = :curv, linecap = :round)
    display(f)
    # ! CairoMakie paints a mesh through a Cairo mesh pattern, which is not anti-aliased, so a
    # thin `:mesh` stroke steps visibly. Raster it finer; this one goes in the README.
    save("recipes/kinetic.png", f; px_per_unit = 4)

    # one width per point feeds every geometry
    @test kinetic(1:10, 1:10; linewidth = 3).plot.pointwidths[] == fill(3.0, 10)
    # the default widthrange is (0.25, 7) .* basewidth, and basewidth inherits the theme's 1.5
    @test kinetic(1:3, [0.0, 1.0, 0.0]; linewidth = :y).plot.pointwidths[] ≈ [0.375, 10.5, 0.375]
    @test kinetic(
        1:3, [0.0, 1.0, 0.0]; linewidth = :y,
        widthrange = (2, 6)
    ).plot.pointwidths[] ≈ [2, 6, 2]
    # the pipeline is lazy: read the node so the `map!` actually runs
    @test throws_with(
        () -> kinetic(1:3, 1:3; linewidth = :nope).plot.pointwidths[],
        "linewidth must be"
    )

    for mode in (:curv, :x, :y)
        w = kinetic(1:10, 1:10; linewidth = mode, geometry = :segments).plot.linewidths[]
        @test length(w) == 18 && all(isfinite, w)
    end
    # nothing crowds an open straight line, so it draws at the full width throughout
    @test allequal(kinetic(1:10, 1:10).plot.pointwidths[])
    @test !allequal(kinetic(x, y; geometry = :segments).plot.linewidths[])

    # a segment takes the mean of its two point widths, each repeated over the pair
    @test TimeseriesMakie.segmentwidths([1.0, 11.0, 1.0]) ≈ [6.0, 6.0, 6.0, 6.0]

    # too few points to measure any crowding, and a lone point's degenerate segment
    @test length(kinetic([0.0, 1.0], [0.0, 2.0]; geometry = :segments).plot.linewidths[]) == 2
    @test length(kinetic([0.0], [0.0]; geometry = :segments).plot.linewidths[]) == 2
    @test length(kinetic(1:10, 1:10; linewidth = 3, geometry = :segments).plot.linewidths[]) ==
        18

    # a NaN break must not poison the arc length and leave every width NaN
    w = kinetic([0.0, 1.0, NaN, 3.0, 4.0], [0.0, 1.0, NaN, 1.0, 0.0]).plot.pointwidths[]
    @test length(w) == 5 && all(isfinite, w)
end

@testitem "Kinetic crowding" setup = [Setup] begin
    # `ballradius` has to reproduce both closed forms: a tight turn and a near miss are meant to
    # be the same measurement of how much room the curve has
    φ = range(0, 2π, length = 400)[1:(end - 1)]
    for R in (5.0, 40.0, 200.0)
        r = TimeseriesMakie.ballradius(R .* cos.(φ), R .* sin.(φ), 1.0e6)
        @test all(≈(R; rtol = 1.0e-5), r[2:(end - 1)]) # the open ends have a one-sided normal
    end
    d = 7.0
    X = vcat(range(0, 300, length = 500), range(300, 0, length = 500))
    Y = vcat(fill(0.0, 500), fill(d, 500))
    @test all(≈(d / 2; rtol = 1.0e-6), TimeseriesMakie.ballradius(X, Y, 1.0e6)[100:400])

    # the slope limit stays under its bound and never exceeds its rate
    b = [10.0, 10, 10, 1, 10, 10, 10]
    w = TimeseriesMakie.slopelimit(b, collect(0.0:6.0), 2.0)
    @test w ≈ [7, 5, 3, 1, 3, 5, 7]
    @test all(w .<= b) && maximum(abs, diff(w)) <= 2 + 1.0e-9

    t = range(0, 1, length = 3000)
    burst = sin.(2π .* 1.5 .* t) .+
        0.45 .* sin.(2π .* 45 .* t) .* exp.(-((t .- 0.5) ./ 0.04) .^ 2)
    f = Figure(size = (900, 300))
    p = kinetic!(Axis(f[1, 1]), t, burst)
    Makie.colorbuffer(f) # resolve the projection the widths are measured in
    w = p.pointwidths[]
    inside = abs.(t .- 0.5) .< 0.06
    @test mean(w[inside]) < 0.4 * mean(w[.!inside]) # the burst is the crowded part
    @test maximum(abs, diff(w)) < 1 # and it gets there gradually

    # `crowding` is the fraction of the available room the stroke fills
    @test mean(kinetic(t, burst; crowding = 0.25).plot.pointwidths[]) <
        mean(kinetic(t, burst; crowding = 1.0).plot.pointwidths[])
    # `widthrange` bounds the result
    w = kinetic(t, burst; widthrange = (2, 6)).plot.pointwidths[]
    @test minimum(w) >= 2 - 1.0e-9 && maximum(w) <= 6 + 1.0e-9
    # a lower `taper` flattens the profile
    @test std(kinetic(t, burst; taper = 0.005).plot.pointwidths[]) <
        std(kinetic(t, burst; taper = 0.2).plot.pointwidths[])
end

@testitem "Kinetic stroke mesh" setup = [Setup] begin
    using TimeseriesMakie: strokemesh

    # a horizontal line of constant width fills a band of that width, with round caps of radius w/2
    P = Point2f.(0:10:100, 0)
    V, F, S = strokemesh(P, fill(6.0, length(P)))
    @test maximum(last, V) - minimum(last, V) ≈ 6 atol = 1.0e-3   # quads are exact
    @test minimum(first, V) ≈ -3 atol = 0.2                     # caps are polygons: 0.2 px chord
    @test maximum(first, V) ≈ 103 atol = 0.2
    @test length(S) == length(V) && all(in(eachindex(P)), S)
    @test all(f -> all(in(eachindex(V)), f), F)

    # the taper is linear between the two end widths
    V, _, _ = strokemesh(Point2f[(0, 0), (100, 0)], [2.0, 10.0])
    @test maximum(abs(v[2]) for v in V if abs(v[1]) < 1.0e-3) ≈ 1 atol = 1.0e-3
    @test maximum(abs(v[2]) for v in V if abs(v[1] - 100) < 1.0e-3) ≈ 5 atol = 1.0e-3

    # a right-angle turn gets a fan on the outer corner and nothing on the inner side
    V, _, S = strokemesh(Point2f[(0, 0), (50, 0), (50, 50)], fill(10.0, 3))
    corner = Point2f(50, 0)
    ring = [v for (v, s) in zip(V, S) if s == 2 && abs(norm(v - corner) - 5) < 1.0e-3]
    @test any(v -> v[1] > 50 && v[2] < 0, ring)
    @test !any(v -> v[1] < 50 - 1.0e-3 && v[2] > 1.0e-3, ring)

    # a turn too small to open a visible gap emits no fan
    straight = strokemesh(Point2f[(0, 0), (50, 0), (100, 0)], fill(4.0, 3))[2]
    nearly = strokemesh(Point2f[(0, 0), (50, 0), (100, 0.01)], fill(4.0, 3))[2]
    @test length(nearly) == length(straight)

    # degenerate input: a lone point is a dot, repeated points and NaNs do not poison the mesh
    V, F, _ = strokemesh([Point2f(3, 4)], [2.0])
    @test !isempty(F)
    @test all(v -> abs(norm(v - Point2f(3, 4)) - 1) < 1.0e-3 || v == Point2f(3, 4), V)
    V, _, _ = strokemesh(Point2f[(0, 0), (0, 0), (10, 0)], fill(2.0, 3))
    @test all(v -> all(isfinite, v), V)
    V, _, _ = strokemesh(Point2f[(0, 0), (10, 0), (NaN, NaN), (20, 0), (30, 0)], fill(2.0, 5))
    @test all(v -> all(isfinite, v), V)
end

@testitem "Kinetic stroke outline" setup = [Setup] begin
    # a uniform colour draws as one filled outline, which CairoMakie anti-aliases; a per-point
    # colour needs the triangles, which it paints through a mesh pattern and leaves hard-edged
    x = range(-4π, 4π, length = 2000)
    y = sinc.(x)
    f = Figure(size = (600, 300))
    ax = Axis(f[1, 1])
    hidedecorations!(ax)
    hidespines!(ax)
    p = kinetic!(ax, x, y; linewidth = 6)
    @test Makie.plotkey(typeof(p.plots[1])) === :poly
    @test length(p.strokerings[]) == 1
    @test Makie.plotkey(typeof(kinetic(1:50, sin.(1:50); color = 1:50).plot.plots[1])) === :mesh

    # the regression this exists for: more than two grey levels across the edge
    mktempdir() do dir
        file = joinpath(dir, "outline.png")
        save(file, f)
        img = CairoMakie.FileIO.load(file)
        shades = unique(round.(Float64.(CairoMakie.Colors.red.(img[:, 600])), digits = 2))
        @test length(shades) > 2
    end

    # a NaN breaks the stroke into separate rings, and a lone point closes into a dot
    pn = kinetic([0.0, 1.0, NaN, 3.0, 4.0], [0.0, 1.0, NaN, 1.0, 0.0]).plot
    Makie.colorbuffer(current_figure())
    @test length(pn.strokerings[]) == 2
    p1 = kinetic([0.0], [0.0]).plot
    Makie.colorbuffer(current_figure())
    @test length(p1.strokerings[]) == 1 && length(only(p1.strokerings[])) > 3
    # repeated points carry no direction, so they must not produce an empty or NaN ring
    pr = kinetic(zeros(5), zeros(5)).plot
    Makie.colorbuffer(current_figure())
    @test length(pr.strokerings[]) == 1 && all(all(isfinite, v) for v in only(pr.strokerings[]))
end

@testitem "Kinetic geometry" setup = [Setup] begin
    # CairoMakie cannot stroke a varying width, so `:auto` picks the pixel-space mesh
    @test TimeseriesMakie.autogeometry() === :mesh
    @test kinetic(1:10, 1:10).plot.plots[1] isa Poly            # uniform colour: one outline
    @test kinetic(1:5, 1:5; color = 1:5).plot.plots[1] isa Mesh # per-point colour: triangles
    @test kinetic(1:10, 1:10; geometry = :segments).plot.plots[1] isa LineSegments
    @test throws_with(() -> kinetic(1:3, 1:3; geometry = :nope), "geometry must be")

    # :lines hands the per-point widths to one `lines!`, which GLMakie renders natively
    p = kinetic(1:10, 1:10; geometry = :lines).plot
    @test p.plots[1] isa Lines && length(p.plots[1].linewidth[]) == 10
    # widths are pixels, so limits come from the points alone
    @test Makie.widths(Makie.data_limits(p))[1:2] ≈ [9, 9]

    # the stroke is w pixels wide however anisotropic the axis
    f = Figure(size = (200, 800))
    ax = Axis(f[1, 1]; limits = (0, 10, -1.0e-3, 1.0e-3))
    p = kinetic!(ax, 0:10, zeros(11); linewidth = 4, geometry = :mesh, color = 1:11)
    Makie.colorbuffer(f) # resolves the camera and the projected nodes
    ys = last.(p.strokeverts[])
    @test maximum(ys) - minimum(ys) ≈ 4 atol = 1.0e-2
    @test Makie.widths(Makie.data_limits(p))[1] ≈ 10 # pixel geometry never leaks into limits

    # zooming changes the projected points, not the pixel width
    ax.limits = (0, 5, -1, 1)
    Makie.colorbuffer(f)
    ys = last.(p.strokeverts[])
    @test maximum(ys) - minimum(ys) ≈ 4 atol = 1.0e-2

    # per-point colours expand onto the emitted vertices
    fap = kinetic(1:5, 1:5; color = 1:5, geometry = :mesh)
    Makie.colorbuffer(fap.figure)
    @test length(fap.plot.strokecolor[]) == length(fap.plot.strokeverts[])

    # sparse points and alpha below 1 are where the mesh earns its keep
    f = Figure(size = (600, 300))
    x = range(-4π, 4π, length = 40)
    y = sinc.(x)
    kinetic!(
        Axis(f[1, 1]; title = ":segments"), x, y; linewidthscale = 2,
        color = (:black, 0.4), geometry = :segments
    )
    kinetic!(
        Axis(f[1, 2]; title = ":mesh"), x, y; linewidthscale = 2,
        color = (:black, 0.4), geometry = :mesh
    )
    save("recipes/kinetic_mesh.png", f)
end

@testitem "Trail 2D" setup = [Setup] begin
    f = Figure(size = (400, 400))

    ϕ = 0:0.1:(8π) |> reverse
    x = ϕ .* exp.(ϕ .* im)
    y = imag.(x)
    x = real.(x)

    # * Default
    ax = Axis(f[1, 1], title = "Default")
    trail!(ax, x, y)

    # * Colormap
    ax = Axis(f[1, 2], title = "Colormap")
    trail!(ax, x, y; color = 1:500)

    # * Alpha
    ax = Axis(f[2, 1], title = "Alpha^3")
    trail!(ax, x, y; alpha = Base.Fix2(^, 3))

    # * Shorter trail
    ax = Axis(f[2, 2], title = "Shorter trail")
    trail!(ax, x, y; n_points = 100)

    linkaxes!(contents(f.layout))
    hidedecorations!.(contents(f.layout))
    save("recipes/trail.png", f)

    # * Animation
    f = Figure(size = (300, 300))
    r = 50
    ax = Axis(f[1, 1], limits = ((-r, r), (-r, r)))
    xy = Observable([Point2f(first.([x, y]))])
    p = trail!(ax, xy, n_points = 100)
    hidedecorations!(ax)

    record(f, "recipes/trail_animation.mp4", zip(x, y)) do _xy
        xy[] = push!(xy[], Point2f(_xy))
    end

    # A scalar alpha is a uniform transparency, not a profile: it must not be normalised, and
    # must not be read as a one-element collection that truncates the trail.
    p = trail(1:10, 1:10; alpha = 0.5).plot
    @test p.final_n_points[] == 10
    @test all(==(0.5), p.processed_alpha[])
    @test trail(1:10, 1:10; alpha = identity).plot.processed_alpha[][[1, end]] == [0.0, 1.0]

    # A constant colour vector has no range to normalise; it must pick one real colour rather
    # than a transparent `NaN` sample.
    c = trail(1:10, 1:10; color = ones(10)).plot.final_color[]
    rgb(q) = (q.r, q.g, q.b)
    @test allequal(rgb.(c))
    @test any(!=((0, 0, 0)), rgb.(c))
    @test !allequal(rgb.(trail(1:10, 1:10; color = collect(1.0:10)).plot.final_color[]))

    @test throws_with(() -> trail(1:10, 1:10; color = :red).plot.final_color[], "must be a number")

    # units reach the axis, as for `lines`
    p = trail((1:10)u"s", (2:11)u"V"; alpha = 1)
    @test p.plot.final_x[] == Point2.(1:10, 2:11)
    @test p.axis.dim1_conversion[] isa Makie.UnitfulConversion
end

@testitem "Trajectory" setup = [Setup] begin
    f = Figure(size = (400, 400))

    ϕ = 0:0.1:(8π) |> reverse
    x = ϕ .* exp.(ϕ .* im)
    y = imag.(x)
    x = real.(x)

    # * Default
    ax = Axis(f[1, 1], title = "Default")
    trajectory!(ax, x, y)

    # * Speed
    ax = Axis(f[1, 2], title = "Speed")
    trajectory!(ax, x, y; color = :speed)

    # * Alpha
    ax = Axis(f[2, 1], title = "Time")
    trajectory!(ax, x, y; color = :time)

    # * 3D
    ax = Axis3(f[2, 2], title = "3D")
    trajectory!(ax, x, y, x .* y; color = :speed)

    hidedecorations!.(contents(f.layout))
    save("recipes/trajectory.png", f)

    # * Animation
    f = Figure(size = (300, 300))
    r = 50
    ax = Axis(f[1, 1], limits = ((-r, r), (-r, r)))
    X = Point3f.(zip(x, y, x .* y))
    xyz = Observable(X[[1]])
    p = trajectory!(ax, xyz, color = :speed)
    hidedecorations!(ax)

    record(f, "recipes/trajectory_animation.mp4", X) do _xyz
        xyz[] = push!(xyz[], _xyz)
    end

    # the default color is the speed, not a color of the palette
    @test trajectory([0, 1, 3], [0, 0, 0]).plot.parsed_color[] == [1, 1, 2]
    @test trajectory([0, 1, 3], [0, 0, 0]; cycle = nothing).plot.parsed_color[] == [1, 1, 2]

    # a color can still be picked from the palette
    p = trajectory([0, 1, 3], [0, 0, 0]; color = Cycled(2)).plot
    @test p.plots[1].color[] == Makie.wong_colors()[2]

    # units are dropped, but lengths are brought to one unit, or the speed would be wrong
    @test trajectory([0, 1, 3]u"s", [0, 0, 0]u"m").plot.x[] == Point2.([0, 1, 3], 0)
    p = trajectory([0, 2, 2]u"m", [0, 0, 2]u"km").plot
    @test p.x[] == [Point2(0, 0), Point2(2, 0), Point2(2, 2000)]
    @test p.parsed_color[] == [2, 2, 2000]
    @test trajectory([0, 1]u"km", [0, 5]u"m", 1:2).plot.x[] == Point3.([0, 1], [0, 5], 1:2)
end

@testitem "Shadows" setup = [Setup] begin
    f = Figure(size = (400, 400))

    ϕ = 0:0.1:(8π) |> reverse
    x = ϕ .* exp.(ϕ .* im)
    y = imag.(x)
    x = real.(x)
    z = x .* y

    # * Default
    limits = (extrema(x), extrema(y), extrema(z))
    ax = Axis3(f[1, 1]; title = "Shadows", limits)
    lines!(ax, x, y, z)
    shadows!(ax, x, y, z; limits, linewidth = 0.5, color = :gray)

    hidedecorations!.(contents(f.layout))
    save("recipes/shadows.png", f)

    # * Animation
    f = Figure(size = (200, 200))
    ax = Axis3(f[1, 1]; limits)
    X = Point3f.(zip(x, y, z))
    xyz = Observable(X[[1]])
    lines!(ax, xyz)
    shadows!(ax, xyz; limits, color = :gray, linewidth = 0.1)
    hidedecorations!(ax)

    record(f, "recipes/shadows_animation.mp4", X) do _xyz
        xyz[] = push!(xyz[], _xyz)
    end

    # `swapshadows` is documented to take a single Bool for all three planes, not just a tuple
    @test shadows(1:10, 1:10, 1:10; swapshadows = true).plot.xs[][1][1] ≈ 10
    @test shadows(1:10, 1:10, 1:10; swapshadows = false).plot.xs[][1][1] ≈ 1
    @test shadows(1:10, 1:10, 1:10).plot.xs[][1][1] ≈ 10        # automatic = (true, true, false)

    # unitful coordinates and limits (stripped, since `Point3f` cannot carry units)
    @test length(shadows((1:5)u"m", (1:5)u"m", (1:5)u"m").plot.xs[]) == 5
    lims = ((1.0u"m", 5.0u"m"), (1.0u"m", 5.0u"m"), (1.0u"m", 5.0u"m"))
    @test length(shadows(1:5, 1:5, 1:5; limits = lims).plot.xs[]) == 5

    # `Axis3` takes limits as three pairs or as six numbers
    planes(limits) = (p = shadows(1:2, 3:4, 5:6; limits).plot; (p.xs[][1][1], p.ys[][1][2], p.zs[][1][3]))
    @test all(planes((0, 3, 2, 5, 4, 7)) .≈ (3, 5, 4))
    @test planes((0, 3, 2, 5, 4, 7)) == planes(((0, 3), (2, 5), (4, 7)))
end

@testitem "Traces" setup = [Setup] begin
    f = Figure(size = (800, 200))

    x = 0:0.1:10
    y = range(0, π, length = 5)
    Z = [sin.(x .+ i) for i in y]
    Z = stack(Z)

    ax = Axis(f[1, 1]; title = "Unstacked")
    p = traces!(ax, x, y, Z)
    Colorbar(f[1, 2], p)

    ax = Axis(f[1, 3]; title = "Even")
    p = traces!(ax, x, y, Z; spacing = :even, offset = 1.5)
    Colorbar(f[1, 4], p)

    ax = Axis(f[1, 5]; title = "Close")
    p = traces!(ax, x, y, Z; spacing = :close, offset = 1.5)
    Colorbar(f[1, 6], p)

    save("recipes/traces.png", f)

    # A numeric spacing stacks cumulatively, as `:even` and `:close` do; it is a gap between
    # neighbours, not one constant offset applied to every trace.
    Z0 = repeat(collect(1.0:5), 1, 3)
    @test vec(minimum(traces(1:5, 1:3, Z0; spacing = 10.0).plot.stacked_Z[], dims = 1)) ==
        [1.0, 11.0, 21.0]
    @test vec(minimum(traces(1:5, 1:3, Z0).plot.stacked_Z[], dims = 1)) == [1.0, 1.0, 1.0]
    @test length(traces(1:5, 1:1, zeros(5, 1); spacing = :even).plot.stacked_Z[]) == 5
    @test throws_with(
        () -> traces(1:5, 1:3, zeros(5, 3); spacing = :nope).plot.stacked_Z[],
        "must be a number"
    )

    # colours are generated per plotted point, and the points are `zip`ped to the shorter of the two
    p = traces(1:5, 1:2, zeros(10, 2))
    @test length(p.plot.final_x[]) == length(p.plot.final_color[])

    # `:even` takes one step for all traces, large enough for the widest neighbors
    function offsets(ranges...)
        Z = stack(collect(r) for r in ranges)
        return traces(1:2, axes(Z, 2), Z; spacing = :even).plot.stacked_Z[][1, :] .- Z[1, :]
    end
    @test offsets((0, 1), (0, 1), (0, 5), (0, 5)) == [0, -5, -10, -15]
    @test offsets((0, 1), (0, 1), (0, 1), (0, 5)) == [0, -5, -10, -15]
    @test offsets((0, 1), (2, 3), (0, 5)) == [0, 3, 6]
    # traces that already fitted keep their step
    @test offsets((0, 1), (0, 1), (0, 1)) == [0, -1, -2]
    @test offsets((0, 1), (5, 6), (-10, -9)) == [0, 4, 8]

    # a `NaN` leaves a gap in its own trace, and does not move or hide the others
    Z = [0.0 0 0; 1 2 3; 0 0 0]
    G = [0.0 NaN 0; 1 2 3; 0 0 0]
    for spacing in (:even, :close)
        stacked(Z) = traces(1:3, 1:3, Z; spacing).plot.stacked_Z[]
        @test isequal(stacked(G), stacked(Z) .+ 0 .* G)
        @test all(isfinite, stacked([[1.0, 2, 3] fill(NaN, 3) [1.0, 2, 3]])[:, [1, 3]])
    end
    closed(Z) = traces(1:3, axes(Z, 2), Z; spacing = :close).plot.stacked_Z[]
    @test closed([[1.0, 2, 3] fill(NaN, 3) [0.0, 0, 0]])[:, [1, 3]] == closed([[1.0, 2, 3] [0.0, 0, 0]]) == [1 3; 2 3; 3 3]
    @test offsets((0, 5), (0, 1), (0, 1)) == [0, -1, -2]
    @test offsets((0, 1), (2, 3), (5, 6)) == [0, 2, 4]
    @test offsets((5, 6), (2, 3), (0, 1)) == [0, -3, -6]

    # labels that are not numbers are not colors either: color by column
    for y in ([:a, :b], ["a", "b"])
        p = traces(1:2, y, zeros(2, 2))
        @test isequal(p.plot.final_color[], [1, 1, NaN, 2, 2, NaN])
        @test Makie.colorbuffer(p.figure) isa AbstractMatrix
    end
end

@testitem "SpikeRaster" setup = [Setup] begin
    times = [1.0, 2.0, 2.5, 5.0, 6.0, 6.5, 7.0]
    ids = [1, 2, 1, 3, 2, 3, 1]

    f = Figure(size = (600, 400))
    spikeraster!(Axis(f[1, 1]; title = "Flat"), times, ids)
    spikeraster!(Axis(f[1, 2]; title = "Sorted by rate"), times, ids; sortby = :rate, rev = true)
    spikeraster!(Axis(f[2, 1]; title = "Vector-of-vectors"), [[1.0, 2.0, 4.0], [3.0], Float64[]])
    spikeraster!(Axis(f[2, 2]; title = "Bool matrix"), [rand() < 0.2 for _ in 1:8, _ in 1:40])
    save("recipes/spikeraster.png", f)
    @test isfile("recipes/spikeraster.png")

    # ids index the y-axis, and a `sortby` vector supplies one key per neuron; both are checked
    # up front rather than surfacing as a `BoundsError` from the row lookup.
    @test throws_with(() -> spikeraster([1.0], [0]).plot.ys[], "≥ 1")
    @test throws_with(() -> spikeraster(times, ids; sortby = [1.0]).plot.ys[], "neurons")
    @test isempty(spikeraster([Float64[], Float64[]]).plot.ys[]) # no spikes at all

    # a `sortby` function is only handed the neurons that actually spiked
    @test length(TimeseriesMakie._raster_rows([10, 10, 3], [1.0, 2.0, 0.5], first, false)) == 10

    trains = [[1.0, 3.0], Float64[]]
    @test spikeraster(trains; rev = true).plot.ys[] == [2, 2]
    for spikes in (trains, Any[trains...], Bool[1 1; 0 0])
        @test spikeraster(spikes; sortby = [2, 1]).plot.ys[] == [2, 2]
        @test throws_with(() -> spikeraster(spikes; sortby = [1]).plot.ys[], "neurons")
    end
    @test spikeraster(trains[1], [1, 1]; sortby = [2, 1]).plot.ys[] == [2, 2]

    struct Recording{T} # a type of another package
        times::T
    end
    Makie.convert_arguments(::Type{<:SpikeRaster}, r::Recording) = (r.times, [1, 1, 2])
    Makie.convert_single_argument(::Recording) = [Point2f(1, 1)] # for other plots
    g = spikeraster(Recording([1.0, 2.0, 3.0]u"s"); sortby = :rate)
    @test Makie.colorbuffer(g) isa AbstractMatrix
    @test g.plot.ys[] == [2, 2, 1]

    g = spikeraster(1:3, identity)
    @test g.plot.ys[] == 1:3
    Makie.update!(g.plot, 1:3, [1, 2, 1])
    @test g.plot.ys[] == [1, 2, 1]
    g = spikeraster(1:3, ["a", "b", "a"]; axis = (; dim2_conversion = Makie.CategoricalConversion()))
    @test g.plot.ys[] == [1, 2, 1]
    Makie.update!(g.plot, 1:3, Any[:c, "d", :c])
    @test g.plot.ys[] == [1, 2, 1]
    @test spikeraster(Makie.OffsetArray(Bool[1 0 1; 0 1 0], 2:3, 1:3)).plot.ys[] == [2, 3, 2]

    spikes = Observable{Any}(trains)
    g = spikeraster(spikes; sortby = :rate)
    @test Makie.colorbuffer(g) isa AbstractMatrix
    @test g.plot.ys[] == [2, 2]
    spikes[] = [trains..., [2.0]]
    Makie.update!(g.plot; sortby = first)
    @test g.plot.ys[] == [2, 2, 3]
    spikes[] = Recording([1.0, 2.0, 3.0])
    @test g.plot.ys[] == [1, 1, 2]
end

@testitem "PSTH" setup = [Setup] begin
    times = repeat(1.0:10.0, inner = 8)
    f = Figure(size = (600, 200))
    psth!(Axis(f[1, 1]; title = "Count"), times; binwidth = 1.0, normalization = :count)
    psth!(Axis(f[1, 2]; title = "Rate"), times; binwidth = 2.0, normalization = :rate)
    save("recipes/psth.png", f)
    @test isfile("recipes/psth.png")

    # unitful spike times: the bin width is compared against `zero(w)`, not a bare `0`
    @test length(psth((1.0:10.0)u"s").plot.xs[]) > 0
    @test length(psth(fill(2.0u"s", 5)).plot.xs[]) > 0        # a single distinct time
    @test length(psth([1.0, NaN, 2.0, 3.0]).plot.xs[]) > 0    # a non-finite time is dropped
    p = psth([0.0, 1.0]u"s"; binwidth = 250u"ms").plot        # centers and widths share one unit
    @test (p.xs[], p.barwidth[], p.ys[]) == ([0.125, 0.375, 0.625, 0.875], 0.25, [4, 0, 0, 4])
end

@testitem "RateMap" setup = [Setup] begin
    S = [rand() < 0.15 for _ in 1:20, _ in 1:200]
    f = Figure(size = (600, 200))
    ratemap!(Axis(f[1, 1]; title = "Bin index"), S; binwidth = 10)
    ratemap!(Axis(f[1, 2]; title = "Real time"), collect(1:200) .* 0.1, S; binwidth = 10)
    save("recipes/ratemap.png", f)
    @test isfile("recipes/ratemap.png")

    # a `binwidth` wider than the raster still yields one bin, rather than zero bins and a
    # `BoundsError` from the empty time axis
    @test size(ratemap(rand(Bool, 3, 4); binwidth = 10).plot.Z[]) == (1, 3)
    @test size(ratemap(rand(Bool, 3, 7); binwidth = 2).plot.Z[]) == (3, 3)
    @test throws_with(() -> ratemap(collect(1.0:3), rand(Bool, 3, 7)).plot.Z[], "columns")
end

@testitem "Kinetic parameterization" setup = [Setup] begin
    import TimeseriesMakie: crowdwidths, farroom, nearroom, densify, ballradius
    Point2f = CairoMakie.Point2f

    # --- basewidth inherits the theme, and widthrange/searchradius derive from it ---------------
    p = kinetic(1:10, 1:10).plot
    @test p.basewidth[] == 1.5                                   # Makie's own theme default
    @test p.resolved_widthrange[] == (0.25 * 1.5, 7 * 1.5)
    @test p.resolved_searchradius[] == 7 * 1.5 / (2 * 0.5)       # maximum(widthrange) / 2crowding

    # a theme with heavier lines carries through without further tuning
    with_theme(linewidth = 4) do
        q = kinetic(1:10, 1:10).plot
        @test q.basewidth[] == 4
        @test q.resolved_widthrange[] == (1.0, 28.0)
    end
    # ... and an explicit basewidth beats the theme
    @test kinetic(1:10, 1:10; basewidth = 2).plot.resolved_widthrange[] == (0.5, 14.0)
    # ... and an explicit widthrange beats both
    @test kinetic(1:10, 1:10; widthrange = (2, 6), basewidth = 9).plot.resolved_widthrange[] ==
        (2, 6)
    @test kinetic(1:10, 1:10; searchradius = 3).plot.resolved_searchradius[] == 3
    # crowding moves the saturation room, so it moves the derived search radius with it
    @test kinetic(1:10, 1:10; crowding = 0.25).plot.resolved_searchradius[] == 10.5 / 0.5

    # a non-numeric theme linewidth must fail loudly rather than propagate into arithmetic
    @test throws_with(
        () -> kinetic(1:10, 1:10; basewidth = :thick).plot.resolved_widthrange[],
        "basewidth must be a number"
    )

    # --- gamma ---------------------------------------------------------------------------------
    @test throws_with(
        () -> kinetic(1:10, 1:10; gamma = 0.5).plot.pointwidths[],
        "gamma must be >= 1"
    )
    wr, cw = (0.375, 10.5), 0.5
    sr = wr[2] / (2cw)
    wiggle = [Point2f(x, 40 + 18sin(x / 2.3) + 6sin(x / 0.31)) for x in range(0, 300; length = 1200)]
    w1 = crowdwidths(wiggle, wr, cw, sr, 1.0, 0.02)
    w3 = crowdwidths(wiggle, wr, cw, sr, 3.0, 0.02)
    @test all(w3 .<= w1 .+ 1.0e-12)                              # gamma >= 1 only ever narrows
    @test minimum(w3) < minimum(w1)                              # and it does narrow the thin end

    # on a curve with an open stretch the ceiling is reached, and gamma is a fixed point there
    straight = [Point2f(x, 0.0) for x in range(0, 300; length = 200)]
    @test maximum(crowdwidths(straight, wr, cw, sr, 1.0, 0.02)) ≈ wr[2]
    @test maximum(crowdwidths(straight, wr, cw, sr, 4.0, 0.02)) ≈ wr[2]

    # --- the floor must not override the measurement ---------------------------------------------
    room(P, s) = min.(ballradius(first.(P), last.(P), s), farroom(P, s), nearroom(P, 3s))
    collides(P, w, r) = count(i -> w[i] / 2 > r[i] * 1.02, eachindex(w)) / length(w)
    dense = [Point2f(x, 40 + 9sin(x / 0.7) + 4sin(x / 0.17)) for x in range(0, 300; length = 2500)]
    rn = room(dense, sr)
    c_new = collides(dense, crowdwidths(dense, wr, cw, sr, 1.0, 0.02), rn)
    # the historical 1.0 px floor sat well above the room this curve has
    c_old = collides(dense, crowdwidths(dense, (1.0, 11.0), cw, 11.0, 1.0, 0.02), room(dense, 11.0))
    # a floor below the tightest room the curve has cannot bind at all
    c_low = collides(dense, crowdwidths(dense, (0.02, wr[2]), cw, sr, 1.0, 0.02), rn)
    @test c_new < c_old            # the default floor is a strict improvement on the old one
    @test c_low < c_new            # and what remains is the floor's doing, not the measurement's
end

@testitem "Kinetic room terms" setup = [Setup] begin
    import TimeseriesMakie: farroom, nearroom, densify, ballradius, crowdwidths
    Point2f = CairoMakie.Point2f

    # --- densify ---------------------------------------------------------------------------------
    Q, own = densify([Point2f(0, 0), Point2f(10, 0)], 1.0)
    @test length(Q) == 11 && Q[1] == Point2f(0, 0) && Q[end] == Point2f(10, 0)
    @test own == vcat(0, fill(1, 10))                # every added point belongs to segment 1
    @test first(densify([Point2f(0, 0), Point2f(0.2, 0)], 1.0)) ==
        [Point2f(0, 0), Point2f(0.2, 0)]
    # a NaN break survives as a break rather than being interpolated across, and the real point
    # after it is not corrupted by `a + (b - a) * 1` when `a` is NaN
    QN, _ = densify([Point2f(0, 0), Point2f(NaN, NaN), Point2f(10, 0)], 1.0)
    @test count(q -> !isfinite(q[1]), QN) == 1
    @test QN[end] == Point2f(10, 0)

    # --- farroom: a strand with no interior vertex is invisible to ballradius alone ---------------
    d = 7.0
    A = [Point2f(x, 0.0) for x in range(0, 300; length = 601)]
    B = [Point2f(300.0, d), Point2f(0.0, d)]          # one long segment, no interior vertices
    P = vcat(A, B)
    @test ballradius(first.(P), last.(P), 1.0e6)[300] > 50        # blind to the strand above
    @test farroom(P, 1.0e6)[300] ≈ d / 2 rtol = 0.05             # farroom finds it

    # a point's own neighbourhood stays with ballradius, so a smooth curve is untouched
    phi = range(0, 2pi, length = 400)[1:(end - 1)]
    circ = [Point2f(40cos(t), 40sin(t)) for t in phi]
    @test all(>=(39.0), farroom(circ, 1.0e6)[10:(end - 10)])

    # a closed curve must be symmetric: arc distance the short way round, or the two sides of the
    # seam bind each other and the taper spreads the notch several vertices deep
    R = 55.0
    ring = [Point2f(R * cos(2pi * k / 12), R * sin(2pi * k / 12)) for k in 0:12]
    @test allequal(round.(farroom(ring, 6.0); digits = 8))
    wring = crowdwidths(ring, (0.375, 10.5), 0.5, 10.5, 1.0, 0.02)
    @test allequal(round.(wring; digits = 8))

    # a tall, narrow excursion spanning several samples, proportioned like a real EEG artifact:
    # each flank is one long segment, and the two flanks sit ~1 px apart in space but 10-80 px
    # apart along the arc. Excluding by ARC distance uses the point's own 98 px segment as the
    # threshold, which swallows the opposite flank entirely and the spike then draws at full width.
    base = [Point2f(0.9k, 0.0) for k in 0:120]
    exc = [
        Point2f(0.9 * 121, 60.0), Point2f(0.9 * 122, 158.0), Point2f(0.9 * 123, 168.0),
        Point2f(0.9 * 124, 100.0), Point2f(0.9 * 125, 27.0),
    ]
    tail = [Point2f(0.9k, 0.0) for k in 126:240]
    sp2 = vcat(base, exc, tail)
    cap2 = 2.69
    fr = farroom(sp2, cap2)
    @test fr[123] < 0.6cap2                       # the opposite flank binds it
    @test fr[125] < 0.6cap2
    @test all(≈(cap2), fr[20:100])                # the open baseline is untouched
    # and it carries through to the drawn width
    w2 = crowdwidths(sp2, (0.3, 3.5), 0.65, cap2, 1.0, 0.02)
    @test w2[123] < 0.5 * maximum(w2)

    # --- nearroom ---------------------------------------------------------------------------------
    flat = [Point2f(x, 0.0) for x in range(0, 100; length = 201)]
    spike = copy(flat)
    spike[101] = Point2f(spike[101][1], 60.0)                    # one sample, far out
    nr = nearroom(spike, 18.0)
    @test nr[101] < 1.0                                          # a one-sample spike has no room
    @test nr[20] > 8.0                                           # the flat run is untouched
    @test all(isfinite, nearroom(flat, 18.0)) && all(>(8.0), nearroom(flat, 18.0))

    # sampling coarser than the window must still span a neighbour: a zero chord becomes log(0)
    # and `slopelimit` then propagates -Inf along the WHOLE curve
    sparse = [Point2f(30.0k, 0.0) for k in 0:10]
    @test all(>(0), nearroom(sparse, 5.0))
    @test all(isfinite, crowdwidths(sparse, (0.375, 10.5), 0.5, 10.5, 1.0, 0.02))

    # --- input that must not fail or erase the stroke ----------------------------------------------
    widths(P; range = (0.375, 10.5), crowding = 0.5) = crowdwidths(P, range, crowding, 10.5, 1, 0.02)
    @test (@allocated farroom(Point2f[(0, 0), (1, 0), (1.0e8, 0)], 10.5)) < 4.0e9 # not a point per pixel
    @test all(==(0.375), widths(Point2f[(0, 0), (100, 0), (NaN, NaN)]; crowding = 0))
    @test all(>(10), widths(Point2f[(0, 0), (0, 0), (100, 0), (200, 0)]; range = (0.0, 10.5)))
    for (name, first, second) in ((:widthrange, (1, 11), (0.5, 6.5)), (:searchradius, 10, 4.5))
        v = Observable{Any}(first)
        p = kinetic(1:3, 1:3; linewidth = :x, name => v).plot
        @test p.pointwidths[] == (name === :widthrange ? [1, 6, 11] : [0.375, 5.4375, 10.5])
        v[] = second
        @test p.pointwidths[] == (name === :widthrange ? [0.5, 3.5, 6.5] : [0.375, 5.4375, 10.5])
        @test p.resolved_searchradius[] == (name === :widthrange ? 6.5 : 4.5)
    end

    # --- NaN safety through the whole pipeline -----------------------------------------------------
    gapped = vcat(
        [Point2f(x, 0.0) for x in range(0, 100; length = 100)],
        [Point2f(NaN, NaN)],
        [Point2f(x, 20.0) for x in range(100, 200; length = 100)]
    )
    @test all(isfinite, farroom(gapped, 10.5))
    @test all(w -> isfinite(w) || isnan(w), nearroom(gapped, 31.5))
    @test all(isfinite, crowdwidths(gapped, (0.375, 10.5), 0.5, 10.5, 1.0, 0.02))
end

@testsnippet PixelWidths begin
    # One data unit per pixel, including at the edges of the axis.
    function widths(points; widthrange = (1, 11), size = (240, 160))
        f = Figure(; size, figure_padding = 0)
        ax = Axis(f[1, 1]; limits = (0, size[1], 0, size[2]))
        hidedecorations!(ax)
        hidespines!(ax)
        p = kinetic!(ax, points; widthrange)
        Makie.colorbuffer(f)
        return p.pointwidths[]
    end
    circle(r, turns = 1) = [
        Point2f(120 + r * cospi(t), 80 + r * sinpi(t))
            for t in range(0, 2turns; length = 200turns)
    ]
end

@testitem "Kinetic repeated orbits" setup = [Setup, PixelWidths] begin
    # Five passes through the same circle have the same 60 px of room.
    for turns in (1, 5)
        @test median(widths(circle(60, turns))) ≈ 11
    end
    t = range(0, 10π; length = 1000)
    g = kinetic(cos.(t), sin.(t))
    Makie.colorbuffer(g)
    @test median(g.plot.pointwidths[]) ≈ 7 * 1.5
end

@testitem "Kinetic zero lower limit" setup = [Setup, PixelWidths] begin
    back = Point2f.([10:40:210; 170:-40:10], 60)
    stem = Point2f[(10, 60), (80, 60), (115, 60), (115, 100), (115, 60), (160, 60), (230, 60)]
    for points in (back, stem, circle(10))
        w = widths(points; widthrange = (0, 11))
        @test all(>(0), w)
        @test maximum(w) > 1
    end
end

@testitem "Kinetic repeated samples" setup = [Setup, PixelWidths] begin
    corner = Point2f[(10, 60), (100, 60), (100, 140)]
    @test widths(corner[[1, 2, 2, 2, 3]]) ≈ fill(11, 5)
    sine = Point2f.(10:10:230, 80 .+ 30sinpi.((0:22) ./ 11))
    @test widths(repeat(sine; inner = 2)) ≈ repeat(widths(sine); inner = 2)
end

@testitem "Kinetic small loops" setup = [Setup, PixelWidths] begin
    # A tangent disk fits inside the circle. Allow for the polygon and smoothing.
    for r in (5, 8, 10, 12)
        @test median(widths(circle(r))) ≈ min(r, 11) rtol = 0.2
    end
end

@testitem "Trail and trajectory on date axes" setup = [Setup] begin
    using Makie.Dates
    dates = DateTime(2026) .+ Hour.(0:3)
    for recipe! in (trail!, trajectory!)
        f = Figure()
        ax = Axis(f[1, 1])
        line = lines!(ax, dates, 1:4)
        @test begin
            p = recipe!(ax, dates, 1:4)
            Makie.colorbuffer(f)
            only(p.plots).converted[] == line.converted[]
        end
    end
end

@testitem "Traces of untyped and date matrices" setup = [Setup] begin
    using Makie.Dates
    Z = [1 4; 2 3; 3 2]
    for spacing in (0, 2)
        @test traces(1:3, 1:2, Matrix{Any}(Z); spacing).plot.stacked_Z[] == Z .+ [0 spacing]
    end
    dates = DateTime(2026) .+ Day.(Z)
    @test traces(1:3, 1:2, dates).plot.stacked_Z[] == Dates.value.(dates)
end

@testitem "Traces with custom conversion" setup = [Setup] begin
    struct Run{T, V}
        t::T
        v::V
    end
    Makie.convert_arguments(::Type{<:Traces}, r::Run) = (r.t, axes(r.v, 2), r.v)
    r = Run(1:3, [1.0 3; 2 4; 3 5])
    @test traces(r).plot.stacked_Z[] == r.v
    @test traces(r; spacing = 2).plot.stacked_Z[] == r.v .+ [0 2]
end

@testitem "Shadows with filtered limits" setup = [Setup] begin
    limits = Iterators.filter(!isnothing, [(0, 3), (2, 5), (4, 7)])
    p = shadows(1:2, 3:4, 5:6; limits).plot
    @test all((p.xs[][1][1], p.ys[][1][2], p.zs[][1][3]) .≈ (3, 5, 4))
end

@testitem "Kinetic search allocations" setup = [Setup, PixelWidths] begin
    import TimeseriesMakie: farroom
    function bytes(P)
        farroom(P, 11.0)
        return @allocated farroom(P, 11.0)
    end
    zoom(z) = Point2f[(-200z, -50z), (120, 80), (200z, -50z)]
    @test bytes(zoom(400)) < 4 * bytes(zoom(1))

    # At fixed sample count, long excursions should not cost a point per pixel.
    for n in (500, 2000)
        x = range(0, 240; length = n)
        y = sinpi.((1:n) .* sqrt(2))
        @test bytes(Point2f.(x, 80 .+ 70y)) < 5 * bytes(Point2f.(x, 80 .+ y))
    end

    # The second strand is outside the viewport and both its ends are far away.
    # It still leaves only 2 px of room on the lower edge.
    P = [Point2f.(0:240, 0); Point2f[(NaN, NaN), (1000, -4), (-1000, -4)]]
    @test widths(P)[121] ≈ 2 atol = 0.01
end

@testitem "Trace color units" setup = [Setup] begin
    y = Quantity[1.0u"s", 1500u"ms", 2.0u"s"]
    Z = [1.0 3 5; 2 4 6]
    @test traces(1:2, y, Z).plot.final_color[][1:3:end] == [1, 1.5, 2]
    @test traces(1:2, reverse(y), Z).plot.final_color[][1:3:end] == [2, 1.5, 1]
    y[2] = 1u"m"
    @test_throws "DimensionError" traces(1:2, y, Z).plot.final_color[]
end

@testitem "Kinetic constant and zero widths" setup = [Setup] begin
    with_theme(linewidth = [1, 2, 3]) do
        @test kinetic(1:3, 1:3; linewidth = 2).plot.pointwidths[] == fill(2, 3)
    end
    @test kinetic(1:3, 1:3; linewidth = 3, widthrange = nothing).plot.pointwidths[] == fill(3, 3)
    with_theme(linewidth = 0) do
        @test kinetic(1:3, 1:3).plot.pointwidths[] == zeros(3)
    end
end

@testitem "Trajectory color updates" setup = [Setup] begin
    f = Figure(size = (200, 100), figure_padding = 0)
    ax = Axis(f[1, 1]; limits = (0, 3, -1, 1))
    hidedecorations!(ax)
    p = trajectory!(ax, [0, 1, 3], zeros(3); linewidth = 8)
    Makie.colorbuffer(f)
    @test p.parsed_color[] == [1, 1, 2]
    red = RGBAf(1, 0, 0, 1)
    for (color, expected) in ((red, red), (Cycled(2), Makie.wong_colors()[2]))
        p.color = color
        pixel = RGBAf(Makie.colorbuffer(f; px_per_unit = 1)[50, 100])
        @test pixel ≈ RGBAf(expected) atol = 0.01
    end
    p.color = [3, 2, 1]
    Makie.colorbuffer(f)
    @test only(p.plots).color[] == [3, 2, 1]
end

@testitem "Kinetic straight runs" setup = [Setup, PixelWidths] begin
    for x in ([10, 11, 230], [10, 11, 12], 0:18:234, [10, 110, NaN, 114, 230])
        @test widths(Point2f.(x, 60)) ≈ fill(11, length(x))
    end
end

@testitem "Traces with negative even offset" setup = [Setup] begin
    Z = [0.0 2 1; 1 3 2; 0 2 1]
    # Moving the second trace below the first takes a step of 3.
    for offset in (-1, -2)
        p = traces(1:3, 1:3, Z; spacing = :even, offset).plot
        @test p.stacked_Z[] == Z .+ offset .* [0 3 6]
    end
end

@testitem "SpikeRaster Float32 sort keys" setup = [Setup] begin
    trains = [Float32[1, nextfloat(1.0f0)], Float32[1, 1]]
    # Only the second sum is exactly 2.
    @test spikeraster(trains; sortby = sum).plot.ys[] == [2, 2, 1, 1]
    @test spikeraster(trains; sortby = (s::Vector{Float64}) -> sum(s)).plot.ys[] == [2, 2, 1, 1]
end

@testsnippet SampledOrbit begin
    orbit(r, turns, n) = [
        Point2(200 + r * cospi(t), 200 + r * sinpi(t))
            for t in range(0, 2turns; length = n)
    ]
end

@testitem "Kinetic coarse repeated orbits" setup = [Setup, PixelWidths, SampledOrbit] begin
    # The five passes share a radius, but their vertices are out of phase.
    for (r, n) in ((60, 20), (190, 20), (190, 40))
        p = orbit(r, 5, 5n + 2)
        @test median(widths(p; size = (400, 400))) ≈ 11
    end
end

@testitem "Kinetic partial and winding loops" setup = [Setup, PixelWidths, SampledOrbit] begin
    # Stopping between turns leaves the radius of the tangent disk unchanged.
    for r in (5, 10), turns in (0.9, 1.02, 1.5, 3.3)
        p = orbit(r, turns, round(Int, 100turns))
        @test median(widths(p; size = (400, 400))) ≈ r rtol = 0.1
    end
end

@testitem "Kinetic orbits with bends and inflections" setup = [Setup, PixelWidths] begin
    # One period has room for a wide stroke. More periods follow the same curve, out of phase.
    function vanderpol(periods)
        u, w = 2.0, 0.0
        path = Point2f[]
        for k in 1:(20_000 + periods * 8860) # 8860 steps per period
            u, w = u + 0.001w, w + 0.001 * (3 * (1 - u^2) * w - u)
            k > 20_000 && k % 20 == 0 && push!(path, (120 + 50u, 80 + 14w))
        end
        return path
    end
    @test median(widths(vanderpol(4))) > 0.8 * median(widths(vanderpol(1)))

    # Both directions along a curve with inflections, in an ordinary axis with rounded pixel coordinates.
    x = sin.(range(0, 20; length = 400))
    for f in (identity, x -> x^2, x -> x^3 - x / 2)
        g = kinetic(x, f.(x); widthrange = (0, 11))
        Makie.colorbuffer(g)
        @test median(g.plot.pointwidths[]) ≈ 11 rtol = 0.05
    end
end

@testitem "Kinetic collinear retracing" setup = [Setup, PixelWidths] begin
    x = 200 .+ 150sin.(range(0, 20; length = 400))
    for widthrange in ((0, 11), (1, 11))
        w = widths(Point2.(x, x); widthrange, size = (400, 400))
        @test median(w) ≈ 11
        @test minimum(w[abs.(x .- 200) .< 100]) ≈ 11 # well clear of either turn
    end
end

@testitem "Kinetic parallel strands" setup = [Setup, PixelWidths] begin
    # There and back, `d` px apart, with a pointed and a square turn.
    pointed(d) = Point2f[[(x, 100) for x in 20:40:300]; [(x, 100 + d) for x in 280:-40:20]]
    square(d) = Point2f[[(x, 100) for x in 20:40:300]; [(x, 100 + d) for x in 300:-40:20]]
    for pair in (pointed, square)
        room(d) = widths(pair(d); widthrange = (0, 11), size = (340, 200))
        for d in (0, 1.0e-4)
            @test all(>(10), room(d)) # one line, up to rounding
        end
        for d in (0.01, 0.2, 0.5, 1, 4)
            @test all(w -> isapprox(w, max(d / 2, 1 / 8); rtol = 0.25), room(d))
        end
    end
end

@testitem "Kinetic narrow spikes in long recordings" setup = [Setup] begin
    # The flanks of a spike lie a small fraction of a pixel apart, but the spike must stay thin.
    for n in (1000, 10_000), shape in ([1], [1, 1], [0.5, 1, 0.5], [0.2, 0.7, 1, 0.7, 0.2])
        y = fill(20.0, n)
        y[n ÷ 2 .+ eachindex(shape)] .+= 100shape
        w = TimeseriesMakie.crowdwidths(Point2f.((1:n) .* 400 / n, y), (1, 11), 0.5, 11, 1, 0.02)
        @test maximum(w[y .> 80]) < 1.5
    end
end

@testitem "Kinetic gradual taper" setup = [Setup, PixelWidths] begin
    # A crossing in the middle of two long strands.
    leg = 0:300
    P = Point2f[[(20 + x, 50 + x / 3) for x in leg]; [(NaN, NaN)]; [(20 + x, 150 - x / 3) for x in leg]]
    w = widths(P; size = (340, 200))[eachindex(leg)]
    ds = hypot(1, 1 / 3)
    @test minimum(w) < 2
    @test w[1] > 10
    @test maximum(abs, diff(log.(w))) <= 0.02ds * (1 + 1.0e-6)
    @test maximum(abs, diff(w)) < 0.5 * 0.02ds * 11 # a constant relative rate has its steepest slope at full width
end

@testitem "Kinetic start of a repeated orbit" setup = [Setup, PixelWidths] begin
    # The path starts on a side of a rounded square, near a corner that narrows every later pass.
    corner(x, y, a) = [Point2f(x + 4cosd(t), y + 4sind(t)) for t in a:5:(a + 90)]
    side(a, b) = [Point2f(a + (b - a) * t) for t in range(0, 1; length = 60)[2:(end - 1)]]
    corners = [corner(210, 160, 0), corner(30, 160, 90), corner(30, 30, 180), corner(210, 30, 270)]
    turn = reduce(vcat, [[corners[k]; side(corners[k][end], corners[mod1(k + 1, 4)][1])] for k in 1:4])
    P = repeat(circshift(turn, -25), 3)
    w = widths(P; size = (240, 200))
    n = length(turn)
    @test w[1] ≈ w[1 + n] rtol = 0.05
    @test w[end] ≈ w[end - n] rtol = 0.05
end
