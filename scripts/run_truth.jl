import AVIDSyntheticData
const ASD = AVIDSyntheticData
using Dates, LMPTools, EPPIonization

include("truth_scenarios.jl")

envstr(k, default) = get(ENV, k, default)
envbool(k, default) = parse(Bool, envstr(k, string(default)))

const PATHSETS = Dict(
    "AVID"        => ASD.buildAVIDpaths,
    "reducedAVID" => ASD.buildreducedAVIDpaths,
    "AVIDplus"    => ASD.buildAVIDpluspaths,
)

function scenariofn(name)
    s = Symbol(name)
    isdefined(@__MODULE__, s) || error("No scenario function `$name` in truth_scenarios.jl")
    return getfield(@__MODULE__, s)
end

scenario = envstr("SCENARIO", "day1")
eppname  = envstr("EPP", "none")
pathset  = envstr("PATHS", "AVID")
stage    = envstr("STAGE", "truth")
ramp     = envbool("RAMP", false) ? ASD.linearramp : nothing
minflux  = parse(Float64, envstr("MINFLUX", "0.0"))
force    = envbool("FORCE", false)
resume   = envbool("RESUME", true)

ASD.resdir!(envstr("RESULTS_DIR", joinpath(pkgdir(ASD), "scripts", "results-v0.5")))

haskey(PATHSETS, pathset) || error("PATHS must be one of $(collect(keys(PATHSETS)))")
buildpaths = PATHSETS[pathset]
paths = buildpaths()
background = scenariofn(scenario)()
epp = eppname == "none" ? nothing : scenariofn(eppname)()
iswait = :hbfcn in keys(background)

# Names match letkf_scenarios.jl; EPP runs on non-AVID path sets get a suffix to avoid collisions
name = if isnothing(epp)
    scenario * "_" * String(nameof(buildpaths))
else
    scenario * "_" * eppname * (pathset == "AVID" ? "" : "_" * pathset)
end

@info "Truth job" scenario eppname pathset stage ramp=!isnothing(ramp) name Threads.nthreads()

if stage == "step"
    (isnothing(epp) || isnothing(ramp) || iswait) && error("STAGE=step requires EPP, RAMP=true and a realistic (non-Wait) scenario")
    t = parse(Int, get(ENV, "TSTEP", get(ENV, "SLURM_ARRAY_TASK_ID", "")))
    1 ≤ t ≤ ASD.DATALENGTH || error("TSTEP must be in 1:$(ASD.DATALENGTH); got $t")
    ASD.rampbatchpropagate(paths, background.dt, epp.patch, epp.ee, ramp;
        elonly=background.elonly, pathstep=background.pathstep, minflux,
        name=name*"_ramp", resume, steps=t:t)
elseif stage == "truth"
    if iswait
        isnothing(ramp) || error("RAMP is not supported for Wait scenarios")
        ASD.waittruth(name, background, epp; paths, force)
    else
        ASD.truth(name, background, epp; paths, force, ramp, minflux, resume)
    end
elseif stage == "negrid"
    ASD.truth_Ne_grid(name, background, epp; force, ramp, minflux)
else
    error("STAGE must be step, truth or negrid; got $stage")
end