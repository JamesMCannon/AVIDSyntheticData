import AVIDSyntheticData
using AVIDSyntheticData: common_simulation, buildAVIDpaths, buildAVIDpluspaths, resdir, resdir!
using Dates, Printf, Statistics
using Parameters, JLD2, ScatteredInterpolation, Proj
using LMPTools

include("truth_scenarios.jl")
# resdir!("results")
resdir!(joinpath(pkgdir(AVIDSyntheticData), "scripts", "results-v0.3"))

"""
    runandplotfullday(scenarios, letkffcn, force=false)

For each of `scenarios` (no EPP), apply the `letkffcn` to estimate the ionosphere and
generate data for plotting.

By default, this skips running `letkffcn` if it's already been run. Set `force=true` to
run `letkffcn` regardless.
"""
function runandplotfullday(scenarios, paths=buildAVIDpaths, force=false)
    for f in scenarios
        s = string(f)
        scenario = s*"_"*string(paths)
        #isdir(resdir(scenario)) || mkdir(resdir(scenario))
        if :hbfcn in keys(f())
            data = AVIDSyntheticData.waittruth(scenario, f(); paths=paths())
        else
            data = AVIDSyntheticData.truth(scenario, f(); paths=paths())
        end
        params() = merge(f(), (;scenario, data))
    end
end


########
# Generate simulated truth observations using the following scenarios.
#
# NOTE: These functions use non-public code repositories. These functions cannot be run
# as-is on general installs.

# Wait and Spies and realistic daytime ionospheres
runandplotfullday((day1, morning1, night1), buildAVIDpaths)
runandplotfullday((day1, morning1, night1), buildAVIDpluspaths)
# runandplotfullday((day1,), letkf1)

# No EPP, realistic nighttime ionosphere
# runandplotfullday((night1,), letkf1)

# Additional realistic nighttime ionospheres, no EPP
# runandplotfullday((night2, night3), letkf1)

# Alternative nighttime prior with β = 0.9 km⁻¹
# runandplotfullday((night1,), letkf4)
