"""
    shadows(x, y, z; kwargs...)
Plots shadows of a 3D trajectory onto the enclosing axis panes.

## Key attributes:

`mode` = `:projection`: The shadowing mode

`swapshadows` = `automatic`: The pane that receives each shadow: `true` is the upper of the `limits`
of that axis, `false` the lower.

Can be:

- `true` or `false`: The same side for all three axes

- `NTuple{3, Bool}`: The side for each axis (x, y, z)

- `automatic`: Defaults to `(true, true, false)`

`limits` = `automatic`: The targeted axis limits, as three pairs or six numbers. To ensure the
shadows align with the axes, it is best to provide the `Axis` limits here. If `automatic`, the
limits are inferred from the data.

_Other attributes are shared with `Makie.Lines`._
"""
@recipe Shadows (x,) begin
    """The shadowing mode"""
    mode = :projection

    """The pane that receives each shadow: the upper (`true`) or lower (`false`) of its `limits`"""
    swapshadows = automatic

    """The targeted axis limits"""
    limits = automatic

    get_drop_attrs(Lines, [])...
end
Makie.conversion_trait(::Type{<:Shadows}) = Makie.PointBased()

function Makie.plot!(plot::Shadows{<:Tuple{<:AbstractVector{<:Point3}}})
    map!(
        plot.attributes, [:x, :mode, :swapshadows, :limits],
        [:xs, :ys, :zs]
    ) do x, mode, swapshadows, limits
        _x = map(Base.Fix2(getindex, 1), x)
        _y = map(Base.Fix2(getindex, 2), x)
        _z = map(Base.Fix2(getindex, 3), x)

        if limits === automatic
            limits = (extrema(_x), extrema(_y), extrema(_z))
        else
            limits = Tuple(limits)
            length(limits) == 6 && (limits = (limits[1:2], limits[3:4], limits[5:6])) # as for `Axis3`
            limits = map(l -> ustrip.(l), limits) # the points are unitless by conversion
        end

        N = length(x)
        if swapshadows === automatic
            swapshadows = (true, true, false)
        elseif swapshadows isa Bool
            swapshadows = (swapshadows, swapshadows, swapshadows)
        end
        planes = map(limits, swapshadows) do l, s
            # `eps` of the value, not `eps()`: the limits may be Float32 or carry units
            p = s ? last(l) + eps(float(last(l))) : first(l) - eps(float(first(l)))
            return fill(p, N)
        end
        if mode === :projection
            xs = map(Point3f, zip(planes[1], _y, _z))
            ys = map(Point3f, zip(_x, planes[2], _z))
            zs = map(Point3f, zip(_x, _y, planes[3]))
        else
            throw(ArgumentError("Unsupported shadow mode: $mode"))
        end
        return (xs, ys, zs)
    end

    rasterize = pop_rasterize!(plot)
    lines!(plot, plot.attributes, plot.xs; rasterize)
    lines!(plot, plot.attributes, plot.ys; rasterize)
    return lines!(plot, plot.attributes, plot.zs; rasterize)
end
# ! `ustrip`: `Point3f` cannot carry units, so unitful coordinates are stripped here
Makie.convert_arguments(::Type{<:Shadows}, x, y, z) = (
    Point3f.(
        zip(
            ustrip.(x), ustrip.(y),
            ustrip.(z)
        )
    ),
)
