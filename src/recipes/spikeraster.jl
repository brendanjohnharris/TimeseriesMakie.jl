# ?------------------------------------ Spike raster ------------------------------------? #
"""
    spikeraster(times, ids; kwargs...)

Scatter a spike raster: one marker per spike at `(time, neuron)`, where `times[k]` and `ids[k]` are
the time and (integer) neuron index of the `k`-th spike.

Alternative single-argument inputs are accepted via `convert_arguments`:

- a vector of per-neuron spike-time vectors (`spikes[n]` = the spike times of neuron `n`) or spike
  trains;
- a `Neuron × Time` boolean matrix (a spike mask; columns index time).

Neurons are numbered from 1 on the y-axis, also if the input is a `ToolsArray` that labels them.

## Key attributes:

- `sortby` = `false`: reorder neurons on the y-axis. `false` keeps the id order; `:rate` sorts by
  spike count; a `Function` maps each neuron's spike-time vector to a sort key; a vector supplies an
  explicit per-neuron key, also for neurons without spikes. `:rate` and functions sort these first.

- `rev` = `false`: reverse the sort order.

_Other attributes are shared with `Makie.Scatter`._
"""
@recipe SpikeRaster (times, ids) begin
    """How to order neurons on the y-axis: `false` (id order), `:rate`, a function of a neuron's
    spike-time vector, or a vector of per-neuron sort keys."""
    sortby = false
    "Reverse the sort order."
    rev = false
    "Marker size (defaults smaller than `Scatter` for dense rasters)."
    markersize = 4
    get_drop_attrs(Scatter, [:markersize])...
end

Makie.conversion_trait(::Type{<:SpikeRaster}) = PairedArguments()

# the number of neurons, also of those without spikes, if the input shows it
nneurons(trains::AbstractVector{<:AbstractVector{<:Real}}) = length(trains)
nneurons(S::AbstractMatrix{<:Bool}) = lastindex(S, 1)    # the rows of an offset array are ids, too
nneurons(spikes...) = nothing
function nneurons(spikes)
    spikes isa AbstractArray{Any} || return nothing
    typed = Makie.convert_single_argument(spikes)        # Makie plots an `Any` array as this
    return typed === spikes ? nothing : nneurons(typed)
end

function Makie.plot!(plot::SpikeRaster{<:Tuple{<:AbstractVector, <:AbstractVector}})
    inputs = [:args, :times, :ids, :sortby, :rev]
    map!(plot.attributes, inputs, [:xs, :ys]) do args, times, ids, sortby, rev
        # Sorting spike trains used to sum in Float64. Keep the original coordinates for plotting.
        t = sortby isa Function && length(args) == 1 && args[1] isa AbstractVector &&
            eltype(times) <: Union{Float16, Float32} ? Float64.(times) : times
        rows = _raster_rows(ids, t, sortby, rev, nneurons(args...))     # neuron id → y-row
        return (times, [rows[Int(id)] for id in ids])
    end
    scatter!(plot, plot.attributes, plot.xs, plot.ys; rasterize = pop_rasterize!(plot))
    return plot
end

# neuron id → y-row permutation from a sort spec. `false` keeps the natural order; otherwise build a
# per-neuron key and rank it (smallest key at the bottom), optionally reversed.
function _raster_rows(ids, times, sortby, rev, nn = nothing)
    if nn === nothing                                    # the highest id, or the length of a longer `sortby`
        nn = Int(maximum(ids; init = sortby isa AbstractVector ? length(sortby) : 0))
    end
    isempty(ids) || minimum(ids) >= 1 ||
        throw(ArgumentError("neuron ids index the y-axis and must be ≥ 1; got a minimum of $(minimum(ids))"))
    rows = sortby === false ? collect(1:nn) : invperm(sortperm(_raster_key(ids, times, sortby, nn)))
    rev && (rows = (nn + 1) .- rows)
    return rows
end

function _raster_key(ids, times, sortby, nn)
    if sortby === :rate                                  # spike count per neuron (∝ rate at fixed T)
        key = zeros(Int, nn)
        for id in ids
            key[Int(id)] += 1
        end
        return key
    elseif sortby isa AbstractVector
        length(sortby) == nn ||
            throw(ArgumentError("`sortby` has $(length(sortby)) entries but there are $nn neurons"))
        return collect(sortby)
    elseif sortby isa Function                           # f(neuron's spike-time vector)
        buckets = [eltype(times)[] for _ in 1:nn]
        for (t, id) in zip(times, ids)
            push!(buckets[Int(id)], t)
        end
        return [isempty(s) ? () : (sortby(s),) for s in buckets] # () sorts before every key
    end
    throw(ArgumentError("`sortby` must be `false`, `:rate`, a function, or a vector; got $sortby"))
end

# per-neuron spike-time vectors → flat (times, ids)
function Makie.convert_arguments(::Type{<:SpikeRaster}, spikes::AbstractVector{<:AbstractVector{<:Real}})
    trains = [trainspikes(s) for s in spikes]
    ids = Int[i for (i, s) in enumerate(trains) for _ in s]
    return (float.(collect(Iterators.flatten(trains))), ids)
end

# Neuron × Time boolean mask → flat (times, ids); the column index is the (unitless) time
function Makie.convert_arguments(::Type{<:SpikeRaster}, S::AbstractMatrix{<:Bool})
    idx = findall(S)
    return ([float(I[2]) for I in idx], [I[1] for I in idx])
end
