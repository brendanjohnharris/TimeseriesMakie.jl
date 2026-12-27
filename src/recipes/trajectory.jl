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
        return (parsed_color,)
    end
    rasterize = pop_rasterize!(plot)
    return lines!(plot, plot.attributes, plot.x; color = plot.parsed_color, cycle = [:color], rasterize) # `cycle` resolves a `Cycled` color
end
Makie.convert_arguments(::Type{<:Trajectory}, x, y) = (zippoints(x, y),)
Makie.convert_arguments(::Type{<:Trajectory}, x, y, z) = (zippoints(x, y, z),)
