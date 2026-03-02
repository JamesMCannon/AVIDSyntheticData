import Imaging
using Imaging: common_simulation, buildAVIDpaths, buildAVIDpluspaths, resdir, resdir!
using Dates, Printf, Statistics
using Parameters, JLD2, ScatteredInterpolation, Proj
using LMPTools

include("truth_scenarios.jl")
# resdir!("results")
resdir!(joinpath(pkgdir(Imaging), "scripts", "results-v0.1"))

"""
    runandplotfullday(scenarios, letkffcn, force=false)

For each of `scenarios` (no EPP), apply the `letkffcn` to estimate the ionosphere and
generate data for plotting.

By default, this skips running `letkffcn` if it's already been run. Set `force=true` to
run `letkffcn` regardless.

See also: [runandplotfulldayepp](@ref)
"""
function runandplotfullday(scenarios, paths=buildAVIDpaths, force=false)
    for f in scenarios
        s = string(f)
        scenario = s*"_"*string(paths)
        isdir(resdir(scenario)) || mkdir(resdir(scenario))
        if :hbfcn in keys(f())
            data = Imaging.waittruth(s, f(); paths=paths())
        else
            data = Imaging.truth(s, f(); paths=paths())
        end
        params() = merge(f(), (;scenario, data))
    end
end


########
# Generate simulated truth observations and estimate the ionosphere using the following
# scenarios.
#
# NOTE: These functions call LWPC using a custom parallelized deployment and use non-public
# code repositories. These functions cannot be run as-is on general installs.

# No EPP, Wait and Spies and realistic daytime ionospheres
runandplotfullday((day1, waitday1), letkf1)
# runandplotfullday((day1,), letkf1)

# No EPP, realistic nighttime ionosphere
# runandplotfullday((night1,), letkf1)

# Additional realistic nighttime ionospheres, no EPP
# runandplotfullday((night2, night3), letkf1)

# Alternative nighttime prior with β = 0.9 km⁻¹
# runandplotfullday((night1,), letkf4)
