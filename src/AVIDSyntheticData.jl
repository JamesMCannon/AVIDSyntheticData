module AVIDSyntheticData

using Dates, DelimitedFiles, LinearAlgebra
using StableRNGs, Parameters, Distributions, JLD2
using AxisKeys, ProgressMeter, Interpolations
using Proj, Contour, GeoStats, ScatteredInterpolation
using Logging, Serialization
using LongwaveModePropagator
using LongwaveModePropagator: QE, ME, waitsparameter

# Unregistered packages. Install in this order.
using GeographicLib  # using Pkg; Pkg.add("https://github.com/anowacki/GeographicLib.jl")
using EPPIonization  # Pkg.add("https://github.com/fgasdia/EPPIonization.jl")
using LMPTools  # Pkg.add("https://github.com/fgasdia/LMPTools.jl")

# Path at which to write output.
const RESDIR = Ref(abspath(joinpath(@__DIR__, "..", "results")))
resdir() = RESDIR[]
resdir(d) = joinpath(resdir(), d)
resdir!(d) = isdir(d) ? RESDIR[] = d : throw(ArgumentError("$(abspath(d)) must be a directory"))
resdir!() = RESDIR[] = normpath(joinpath(@__DIR__, ".."))

"LWPC sometimes fails with low β. Clip the minimum β value to forward models at MIN_BETA."
const MIN_BETA = 0.18
"Sets size of simulated data - effectively sets the maximum number of LETKF iterations."
const DATALENGTH = 10
# Column order of the field matrix returned by `propagate` for Fields.EH;
# matches EE_COMPONENTS in Samplers.jl
const FIELDCOMPONENTS = ("Ez", "Ey", "Ex", "Hz", "Hy", "Hx")

export resdir, resdir!

# consistent random numbers across Julia versions
reset_rng() = StableRNG(1234)
reset_rng(seed) = StableRNG(seed)

include("truthmodes.jl")
include("common.jl")
include("truthqueue.jl")

end  # module