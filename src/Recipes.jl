using Makie
import Makie: Colorant

# Makie converts two arguments to the units of the axis before `plot!`; as one pair, they keep their own.
struct PairedArguments <: Makie.ConversionTrait end
function Makie.expand_dimensions(::PairedArguments, x::AbstractVector, y::AbstractArray)
    types = (eltype(x), eltype(y))
    return all(isconcretetype, types) && any(T -> T <: Quantity{<:Real}, types) ? (x => y,) : nothing
end
Makie.convert_arguments(::PairedArguments, args::Pair) = Tuple(args)

include("recipes/trail.jl")
include("recipes/kinetic.jl")
include("recipes/trajectory.jl")
include("recipes/shadows.jl")
include("recipes/traces.jl")

# neural / event recipes (base forms; specialised for TimeseriesTools arrays in the Tools ext and for
# Dewdrop solutions in Dewdrop's TimeseriesMakie ext)
include("recipes/spikeraster.jl")
include("recipes/psth.jl")
include("recipes/ratemap.jl")
