import AVIDSyntheticData
using Dates
using LMPTools

########
# "Background" scenarios, without EPP

function day1()
    dt = DateTime(2025, 6, 1, 19, 00)  # day
    elonly = false

    pathstep = 50e3  # defined in WGS84!

    σamp, σphase = 0.1, deg2rad(1.0)

    rng = AVIDSyntheticData.reset_rng()

    return (;dt, elonly, pathstep, σamp, σphase, rng)
end

function waitday1()
    dt = DateTime(2025, 6, 1, 19, 00)  # day

    σamp, σphase = 0.1, deg2rad(1.0)
    
    pathstep = 50e3

    rng = AVIDSyntheticData.reset_rng()

    function hbfcn(lon, lat, dt)
        sza = zenithangle(lat, lon, dt)
        coeffh = (2.35, 0.98, -0.17, -0.28, 0.1)
        coeffb = (0.03, 0.01, 0.008, -0.002, -0.008)
        h0, b0 = ferguson(lat, sza, dt)
        hpert = fourierperturbation(sza, coeffh)
        bpert = fourierperturbation(sza, coeffb)
        return h0+hpert, b0+bpert
    end

    return (;dt, hbfcn, pathstep, σamp, σphase, rng)
end


function morning1()
    dt = DateTime(2025, 6, 1, 13, 00)  # day
    elonly = false

    pathstep = 50e3  # defined in WGS84!

    σamp, σphase = 0.1, deg2rad(1.0)

    rng = AVIDSyntheticData.reset_rng()

    return (;dt, elonly, pathstep, σamp, σphase, rng)
end

function waitmorning1()
    dt = DateTime(2025, 6, 1, 13, 00)  # day

    σamp, σphase = 0.1, deg2rad(1.0)
    
    pathstep = 50e3

    rng = AVIDSyntheticData.reset_rng()

    function hbfcn(lon, lat, dt)
        sza = zenithangle(lat, lon, dt)
        coeffh = (2.35, 0.98, -0.17, -0.28, 0.1)
        coeffb = (0.03, 0.01, 0.008, -0.002, -0.008)
        h0, b0 = ferguson(lat, sza, dt)
        hpert = fourierperturbation(sza, coeffh)
        bpert = fourierperturbation(sza, coeffb)
        return h0+hpert, b0+bpert
    end

    return (;dt, hbfcn, pathstep, σamp, σphase, rng)
end

function night1()
    dt = DateTime(2025, 6, 2, 7)  # night
    elonly = false

    σamp, σphase = 0.1, deg2rad(1.0)
    
    pathstep = 50e3

    rng = AVIDSyntheticData.reset_rng()

    return (;dt, elonly, pathstep, σamp, σphase, rng)
end
night2() = merge(night1(), (;dt=DateTime(2020, 3, 2, 8, 00)))  # West coast midnight
night3() = merge(night1(), (;dt=DateTime(2020, 3, 2, 11, 00)))  # pre dawn

function waitnight1()
    dt = DateTime(2025, 6, 2, 7)  # night

    σamp, σphase = 0.1, deg2rad(1.0)
    
    pathstep = 50e3

    rng = AVIDSyntheticData.reset_rng()

    function hbfcn(lon, lat, dt)
        sza = zenithangle(lat, lon, dt)
        coeffh = (2.35, 0.98, -0.17, -0.28, 0.1)
        coeffb = (0.03, 0.01, 0.008, -0.002, -0.008)
        h0, b0 = ferguson(lat, sza, dt)
        hpert = fourierperturbation(sza, coeffh)
        bpert = fourierperturbation(sza, coeffb)
        return h0+hpert, b0+bpert
    end

    return (;dt, hbfcn, pathstep, σamp, σphase, rng)
end
