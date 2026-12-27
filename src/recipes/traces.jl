"""
    traces(x, y, Z; kwargs...)
Plot the columns of `Z` over the domain `x`, colored by `y` (or by column, if `y` holds names).
The axes show the units of `x` and `Z`.

## Key attributes:

- `linecolor` = `automatic`: Sets the color of the traces.

- `spacing` = `0`: The spacing between traces. Can be a number in data space (in the unit of `Z`,
  unless it has its own), or one of the following modes:

    - `:even`: The same step between all traces, large enough that no two neighbors overlap. The traces
      are stacked downwards, or upwards if any of them already lies above the previous one.
    - `:close`: With `offset = 1`, each trace is placed just above the previous one, so that the two touch.

- `offset` = `1`: The offset factor (offset * spacing)

_Other attributes are shared with `Makie.Lines`._
"""
@recipe Traces (x, y, Z) begin
    offset = 1
    spacing = 0
    linecolor = automatic

    get_drop_attrs(Lines, [:color])...
end

# Makie shows the units of the 1st and 2nd arguments on the x and y axes, so `Z` is 2nd until they are converted
struct TraceColumns <: Makie.ConversionTrait end
Makie.conversion_trait(::Type{<:Traces}) = TraceColumns()
function Makie.expand_dimensions(::TraceColumns, x, y, Z::AbstractMatrix)
    return (x, Z, eltype(y) <: Quantity ? ustrip.(y) : y)
end
function Makie.convert_arguments(::Type{<:Traces}, x, Z::AbstractMatrix, y)
    return map(Makie.convert_single_argument, (x, y, Z))
end

function Makie.plot!(
        plot::Traces{
            <:Tuple{
                <:AbstractVector, <:AbstractVector,
                <:AbstractMatrix,
            },
        }
    )
    map!(plot.attributes, [:linecolor, :x, :y, :Z], [:final_color]) do color, x, y, Z
        if color === automatic
            n = min(length(x), size(Z, 1)) # `final_x` zips x with each column, so it truncates too
            y = all(v -> v isa Number, y) ? y : eachindex(y) # names are not colors
            cs = repeat(y', n)
            cs = vcat(cs, fill(NaN, 1, size(cs, 2)))
            return (Iterators.flatten(cs) |> collect,)
        else
            return (color,)
        end
    end

    conversions = Makie.get_conversions(plot)
    map!(plot.attributes, [:args, :Z, :spacing, :offset], [:stacked_Z]) do args, Z, spacing, offset
        c = zeros(size(Z, 2)) .* unit(eltype(Z))
        if spacing isa Symbol
            spacing in (:even, :close) ||
                throw(ArgumentError("`spacing` must be a number, `:even` or `:close`; got `:$spacing`"))
            space = zero(eltype(Z))
            columns = filter(!isempty, map(z -> filter(!isnan, z), eachcol(Z))) # a gap must not hide the later traces
            if spacing === :even && length(columns) > 1
                lo, hi = minimum.(columns), maximum.(columns)
                space = maximum(lo[2:end] .- hi[1:(end - 1)])
                below, above = lo[1:(end - 1)] .- hi[2:end], hi[1:(end - 1)] .- lo[2:end] # steps that place a trace clear of the previous one
                if any(below .< space .< above)
                    space = space < zero(space) ? minimum(below) : maximum(above)
                end
            end
            visible = 1 # the last trace that isn't all `NaN`
            for i in axes(Z, 2)[2:end]
                if spacing === :close
                    gaps = filter(!isnan, Z[:, visible] .- Z[:, i])
                    space = isempty(gaps) ? zero(eltype(Z)) : maximum(gaps)
                end
                c[i] = c[i - 1] + space * offset
                all(isnan, Z[:, i]) || (visible = i)
            end
        else
            if unit(spacing) === NoUnits
                spacing = spacing * unit(eltype(args[2])) # the unit of the values before their conversion
            end
            spacing = Makie.convert_dim_value(conversions, 2, spacing)
            c .= (0:(length(c) - 1)) .* (spacing * offset) # cumulative, as for the symbolic modes
        end
        stacked_Z = Z .+ c'
        return (stacked_Z,)
    end

    map!(plot.attributes, [:x, :stacked_Z], [:final_x]) do x, Z
        xys = map(eachcol(Z)) do _z
            xy = Point2.(zip(x, _z))
            push!(xy, Point2([NaN, NaN] .* unit(eltype(Z))))
            return xy
        end
        return (vcat(xys...),)
    end

    rasterize = pop_rasterize!(plot)
    return lines!(plot, plot.attributes, plot.final_x; color = plot.final_color, rasterize)
end
