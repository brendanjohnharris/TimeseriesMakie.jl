using LinearAlgebra

"""
    trajectory(x, y, [z]; kwargs...)
Plots a colored trajectory in 2D or 3D space. Units are dropped.

## Key attributes:

`color` = `:speed`: The coloring method for the trajectory.

Can be one of:
- `:speed`: Color by the distance between consecutive points
- `:time`: Color by time index
- `<: AbstractVector`: Color by a custom vector of values
- `Union{<:Symbol, <:Colorant}`: Color by a fixed color

_Other attributes are shared with `Makie.Lines`._
"""
@recipe Trajectory (x,) begin
    """The coloring method for the trajectory"""
    color = :speed

    get_drop_attrs(Lines, [:color, :cycle])... # a color cycle would replace the default `color`
end
Makie.conversion_trait(::Type{<:Trajectory}) = Makie.PointBased()

function Makie.plot!(plot::Trajectory{<:Tuple{<:AbstractVector{<:Point}}})
    map!(plot.attributes, [:color, :x], [:parsed_color]) do color, x
        if color === :speed
            if length(x) > 1
                parsed_color = map(norm, diff(x))
                prepend!(parsed_color, parsed_color[1])
            else
                parsed_color = fill(0.0f0, length(x))
            end
        elseif color === :time
            parsed_color = 1:length(x)
        else
            parsed_color = color
        end
        return (Ref{Any}(parsed_color),)
    end
    rasterize = pop_rasterize!(plot)
    if plot.color[] === :speed
        # Lines fixes the color type on first draw. Keep numeric values and index a
        # temporary colormap for a later fixed color or vector of colors.
        map!(
            plot.attributes, [:parsed_color, :x, :colormap, :colorrange, :colorscale],
            [:values, :line_colormap, :line_colorrange, :line_colorscale]
        ) do c, x, cm, cr, scale
            if !(c isa AbstractVector{<:Real})
                c isa Cycled && (c = Makie.get_cycle_attribute(plot.palettes[], :color, c.i, Makie.Cycle(:color)))
                colors = Makie.to_color(c)
                cm = colors isa AbstractVector ? colors : [colors, colors]
                c = colors isa AbstractVector ? eachindex(colors) : ones(Float32, length(x))
                cr = (1, max(2, length(cm)))
                scale = identity
            elseif cr === automatic && scale === identity && !isempty(c)
                # A day in milliseconds is too large for Makie's ±0.5f0 padding.
                v = Float32(first(c))
                if isfinite(v) && v - 0.5f0 == v + 0.5f0 && all(t -> Float32(t) == v, c)
                    cr = (prevfloat(v), nextfloat(v))
                end
            end
            return Ref{Any}(c), Ref{Any}(cm), Ref{Any}(cr), Ref{Any}(scale)
        end
        return lines!(
            plot, plot.attributes, plot.x; color = plot.values, colormap = plot.line_colormap,
            colorrange = plot.line_colorrange, colorscale = plot.line_colorscale, rasterize
        )
    end
    return lines!(plot, plot.attributes, plot.x; color = plot.parsed_color, cycle = [:color], rasterize) # `cycle` resolves a `Cycled` color
end
function Makie.convert_arguments(::Type{<:Trajectory}, x, y)
    any(c -> eltype(c) <: Makie.Dates.TimeType, (x, y)) && return (x, y)
    return (zippoints(x, y),)
end
Makie.convert_arguments(::Type{<:Trajectory}, x, y, z) = (zippoints(x, y, z),)
