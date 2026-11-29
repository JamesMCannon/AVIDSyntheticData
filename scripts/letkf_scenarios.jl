import AVIDSyntheticData
using AVIDSyntheticData: common_simulation, buildreducedAVIDpaths, buildAVIDpaths, buildAVIDpluspaths, resdir, resdir!, GaussianRegion
using Dates, Printf, Statistics
using Parameters, JLD2, ScatteredInterpolation, Proj
using LMPTools

using SatelliteToolboxAtmosphericModels

include("truth_scenarios.jl")
# resdir!("results")
resdir!(joinpath(pkgdir(AVIDSyntheticData), "scripts", "results-v0.4"))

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
            data = AVIDSyntheticData.waittruth(scenario, f(); paths=paths(), force=force)
        else
            data = AVIDSyntheticData.truth(scenario, f(); paths=paths(), force=force)
        end
        params() = merge(f(), (;scenario, data))
    end
end

"""
    runandplotfulldayepp(scenarios, letkffcn, epp, force=false; hBbB=nothing, b0=nothing)

For each of `scenarios` with `epp`, apply the `letkffcn` to estimate the ionosphere and
generate data for plotting.

Optionally provide `hBbB`, a tuple with the prior standard deviation of h′ and β, and `b0`,
the prior mean of β. Otherwise, the prior used is the estimate generated for the `background`
scenario without EPP.

See also: [runandplotfullday](@ref)
"""
function runandplotfulldayepp(scenarios, epp, paths=buildAVIDpaths, force=false; ramp=nothing, minflux=0.0, resume=false)
    for f in scenarios
        s = string(f)
        
        scenario = s*"_"*string(epp)
        
        isdir(resdir(scenario)) || mkdir(resdir(scenario))
        if :hbfcn in keys(f())
            data = AVIDSyntheticData.waittruth(s*"_"*string(epp), f(), epp(); paths=paths(), force=force)
        else
            data = AVIDSyntheticData.truth(s*"_"*string(epp), f(), epp(); paths=paths(), force=force, ramp, minflux, resume)
        end        
    end
end


########

#SpaceIndices.init(SpaceIndices.Celestrak)
# Generate simulated truth observations using the following scenarios.
#
# NOTE: These functions use non-public code repositories. These functions cannot be run
# as-is on general installs.

# Wait and Spies and realistic daytime ionospheres
#runandplotfullday((day1, morning1, night1), buildreducedAVIDpaths, true)
#runandplotfullday((day1, morning1, night1), buildAVIDpaths, true)
#runandplotfullday((day1, morning1, night1), buildAVIDpluspaths)
#runandplotfullday((day1, ), buildAVIDpluspaths)
# runandplotfullday((day1,), letkf1)

# No EPP, realistic nighttime ionosphere
# runandplotfullday((night1,), letkf1)

# Additional realistic nighttime ionospheres, no EPP
# runandplotfullday((night2, night3), letkf1)

# Alternative nighttime prior with β = 0.9 km⁻¹
# runandplotfullday((night1,), letkf4)

#runandplotfulldayepp((day1,), eppa, buildAVIDpaths)
#runandplotfulldayepp((day1,), eppb, buildAVIDpaths)
#runandplotfulldayepp((day1,), eppc, buildAVIDpaths)
#runandplotfulldayepp((day1,), eppd, buildAVIDpaths)

#=
for (scenario_fn, epp_fn) in [(day1, eppa), (day1, eppb), (day1, eppc), (day1, eppd)]
    s    = string(scenario_fn) * "_" * string(epp_fn)
    bg   = scenario_fn()
    ep   = epp_fn()
    AVIDSyntheticData.truth_Ne_grid(s, bg, ep)
end
=#
runandplotfulldayepp((day1,), eppa, buildAVIDpaths, false; ramp=AVIDSyntheticData.linearramp, resume=true)  # ramped
AVIDSyntheticData.truth_Ne_grid("day1_eppa", day1(), eppa(); ramp=AVIDSyntheticData.linearramp)

runandplotfullday((day1, morning1, night1), buildreducedAVIDpaths, false)
runandplotfullday((day1, morning1, night1), buildAVIDpaths, false)

runandplotfulldayepp((day1,), eppb, buildAVIDpaths, false; ramp=AVIDSyntheticData.linearramp, resume=true)  
AVIDSyntheticData.truth_Ne_grid("day1_eppb", day1(), eppb(); ramp=AVIDSyntheticData.linearramp)

runandplotfulldayepp((day1,), eppc, buildAVIDpaths, false; ramp=AVIDSyntheticData.linearramp, resume=true)  
AVIDSyntheticData.truth_Ne_grid("day1_eppc", day1(), eppc(); ramp=AVIDSyntheticData.linearramp)

runandplotfulldayepp((day1,), eppd, buildAVIDpaths, false; ramp=AVIDSyntheticData.linearramp, resume=true)  
AVIDSyntheticData.truth_Ne_grid("day1_eppd", day1(), eppd(); ramp=AVIDSyntheticData.linearramp)

# And for background (no EPP) scenarios if needed:
# AVIDSyntheticData.truth_Ne_grid("day1_noEPP", day1())
