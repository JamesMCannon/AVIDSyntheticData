import AVIDSyntheticData
const ASD = AVIDSyntheticData
using Dates, LMPTools, EPPIonization

include("truth_scenarios.jl")

testpaths() = filter(p -> ASD.pathname(p) in ("NML-PIN", "NML-RAB"), ASD.buildAVIDpaths())

const PATHSETS = Dict("AVID" => ASD.buildAVIDpaths, "reducedAVID" => ASD.buildreducedAVIDpaths,
                      "AVIDplus" => ASD.buildAVIDpluspaths, "test" => testpaths)

function scenariofn(name)
    s = Symbol(name)
    isdefined(@__MODULE__, s) || error("No scenario function `$name` in truth_scenarios.jl")
    return getfield(@__MODULE__, s)
end

"""
    parserun(spec; minflux=0.0) → TruthRun

Run from `scenario:epp:pathset:ramp` (`epp` = `none` for a background run), named as `truth`
names its output. A single-sample EPP run perturbs every segment (minflux = -Inf), as
`batchpropagate` does.
"""
function parserun(spec; minflux=0.0)
    scenario, eppname, pathset, ramp = split(spec, ':')
    background = scenariofn(scenario)()
    :hbfcn in keys(background) && error("$spec: Wait scenarios are not supported by the queue")
    buildpaths = get(PATHSETS, pathset) do
        error("$spec: path set must be one of $(collect(keys(PATHSETS)))")
    end
    isramp = parse(Bool, ramp)
    if eppname == "none"
        isramp && error("$spec: a ramp needs an EPP scenario")
        return ASD.TruthRun(scenario * "_" * String(nameof(buildpaths)), scenario, background, "", nothing,
                            buildpaths(), [0], nothing, -Inf)
    end
    name = scenario * "_" * eppname * (pathset == "AVID" ? "" : "_" * pathset) * (isramp ? "_ramp" : "")
    epp = scenariofn(eppname)()
    return isramp ?
        ASD.TruthRun(name, scenario, background, eppname, epp, buildpaths(), collect(1:ASD.DATALENGTH),
                     ASD.linearramp, minflux) :
        ASD.TruthRun(name, scenario, background, eppname, epp, buildpaths(), [0], nothing, -Inf)
end

resultsdir = mkpath(ENV["RESULTS_DIR"])
ASD.resdir!(resultsdir)
dir = ENV["JOB_DIR"]
runs = [parserun(s; minflux=parse(Float64, get(ENV, "MINFLUX", "0.0"))) for s in split(ENV["RUNS"])]
step = get(ENV, "JOB_STEP", "run")

if step == "run"
    ASD.queueworker(runs, dir; task=ENV["VAL_TASK"], jobid=ENV["CLAIM_JOBID"],
        target_hours=parse(Float64, get(ENV, "VAL_TARGET_HOURS", "6")),
        idle_minutes=parse(Float64, get(ENV, "IDLE_MINUTES", "20")),
        item_hours=parse(Float64, get(ENV, "ITEM_HOURS", "0.5")))
elseif step == "status"
    ASD.queuestatus(runs, dir)
elseif step == "assemble"
    incomplete = ASD.assembletruth(runs, dir)
    isempty(incomplete) || (println("Incomplete runs: ", join(incomplete, ", ")); exit(1))
else
    error("JOB_STEP must be run, status or assemble; got $step")
end