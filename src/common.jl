"""
    common_simulation()

Return parameters common to all scenarios.
"""
function common_simulation()
    modelproj = esri_102010()

    # Simulation boundaries
    west, east = -136.5, -91
    south, north = 46, 64

    return (;modelproj, west, east, south, north)
end

"""
    pathname(p)

Return path name string for (transmitter, receiver) path tuple `p`.
"""
pathname(p) = p[1].name*"-"*p[2].name

"""
    buildAVIDpaths()

Return a vector of `(Transmitter, Receiver)` propagation paths from the Array for VLF Imaging of the D-region (AVID).
"""
function buildAVIDpaths()
    transmitters = [
        Transmitter{VerticalDipole}(TRANSMITTER[:NLK].name, TRANSMITTER[:NLK].latitude, TRANSMITTER[:NLK].longitude, TRANSMITTER[:NLK].antenna, TRANSMITTER[:NLK].frequency,240e3),    
        Transmitter{VerticalDipole}(TRANSMITTER[:NML].name, TRANSMITTER[:NML].latitude, TRANSMITTER[:NML].longitude, TRANSMITTER[:NML].antenna, TRANSMITTER[:NML].frequency, 235e3)
    ]
    receivers = [
        Receiver("WHI", 60.751, -135.101, 0.0, VerticalDipole()),
        Receiver("CH", 58.763, -94.080, 0.0, VerticalDipole()),
        Receiver("RAB", 58.222, -103.680, 0.0, VerticalDipole()),
        Receiver("FSM", 60.026, -111.931, 0.0, VerticalDipole()),
        Receiver("CAL", 51.654, -128.133, 0.0, VerticalDipole()),
        Receiver("FSI", 61.757, -121.229, 0.0, VerticalDipole()),
        Receiver("JU", 58.590, -134.904, 0.0, VerticalDipole()),
        Receiver("PRU", 54.310, -130.326, 0.0, VerticalDipole()),
        Receiver("PIN", 50.258, -95.865, 0.0, VerticalDipole()),
        Receiver("ISL", 53.855, -94.660, 0.0, VerticalDipole()),
        Receiver("GIL", 56.377, -94.644, 0.0, VerticalDipole())
    ]
    paths = [(tx, rx) for tx in transmitters for rx in receivers]

    return paths
end

"""
    buildAVIDpluspaths()

Return a vector of `(Transmitter, Receiver)` propagation paths from AVID including an AARDVARK receiver near Edmonton.
"""
function buildAVIDpluspaths()
    transmitters = [
        Transmitter{VerticalDipole}(TRANSMITTER[:NLK].name, TRANSMITTER[:NLK].latitude, TRANSMITTER[:NLK].longitude, TRANSMITTER[:NLK].antenna, TRANSMITTER[:NLK].frequency,240e3),    
        Transmitter{VerticalDipole}(TRANSMITTER[:NML].name, TRANSMITTER[:NML].latitude, TRANSMITTER[:NML].longitude, TRANSMITTER[:NML].antenna, TRANSMITTER[:NML].frequency, 235e3)
    ]
    receivers = [
        Receiver("WHI", 60.751, -135.101, 0.0, VerticalDipole()),
        Receiver("CH", 58.763, -94.080, 0.0, VerticalDipole()),
        Receiver("RAB", 58.222, -103.680, 0.0, VerticalDipole()),
        Receiver("FSM", 60.026, -111.931, 0.0, VerticalDipole()),
        Receiver("CAL", 51.654, -128.133, 0.0, VerticalDipole()),
        Receiver("FSI", 61.757, -121.229, 0.0, VerticalDipole()),
        Receiver("JU", 58.590, -134.904, 0.0, VerticalDipole()),
        Receiver("PRU", 54.310, -130.326, 0.0, VerticalDipole()),
        Receiver("PIN", 50.258, -95.865, 0.0, VerticalDipole()),
        Receiver("ISL", 53.855, -94.660, 0.0, VerticalDipole()),
        Receiver("GIL", 56.377, -94.644, 0.0, VerticalDipole()),
        Receiver("ED", 53.147, 113.343, 0.0, VerticalDipole())
    ]
    paths = [(tx, rx) for tx in transmitters for rx in receivers]

    return paths
end

"""
    pathpts(tx, rx; dist=100e3) → (line, wpts)

Return a `GeodesicLine` and waypoints `wpts` from `tx` to `rx` of path tuple `p`
with waypoints every `dist` meters along the path.
"""
function pathpts(tx, rx; dist=100e3)
    line = GeodesicLine(tx, rx)
    wpts = waypoints(line; dist=dist)[1:end-1]

    return line, wpts
end

"Localize grid points to propagation paths using `obs2grid_distance`."
struct Localizer
    lengthscale::Float64
    west::Float64
    east::Float64
    south::Float64
    north::Float64
end
(l::Localizer)(lonlat) = anylocal(filterbounds!(
    obs2grid_distance(lonlat, buildpaths(); r=l.lengthscale), lonlat, l.west, l.east, l.south, l.north
))

function localize!(v, x_grid, y_grid, localizationfcn, modelproj)
    xy_grid = densify(x_grid, y_grid)
    trans = Proj.Transformation(modelproj, wgs84())
    lola = trans.(parent(parent(xy_grid)))
    locmask = localizationfcn(lola)

    v[.!locmask] .= NaN

    return v
end

"""
    waittruth(name, background, epp=nothing; force=false)

Generate simulated truth observations when the truth ionosphere has a Wait and Spies
exponential profile.
"""
function waittruth(name, background, epp=nothing; force=false, paths=buildAVIDpaths())
    @unpack dt, pathstep, hbfcn, rng, σamp, σphase = background

    obs_fname = resdir(name*".jld2")
    if force || !isfile(obs_fname)
        if isnothing(epp)
            obsamp, obsphase = waitbatchpropagate(paths, dt, hbfcn; pathstep)
        else
            @unpack patch = epp
            obsamp, obsphase = waitbatchpropagate(paths, dt, hbfcn, patch; pathstep)
        end

        jldsave(obs_fname; obsamp, obsphase)
    else
        f = jldopen(obs_fname, "r")
        obsamp, obsphase = f["obsamp"], f["obsphase"]
    end

    npaths = length(paths)
    data = KeyedArray(Array{Float64,3}(undef, 4, npaths, DATALENGTH);
        field=[:amp, :phase, :amp_noiseless, :phase_noiseless], path=pathname.(paths), t=1:DATALENGTH)
    data(:amp_noiseless) .= obsamp
    data(:phase_noiseless) .= obsphase
    data(:amp) .= obsamp .+ σamp.*randn(rng, npaths, DATALENGTH)
    data(:phase) .= obsphase .+ σphase.*randn(rng, npaths, DATALENGTH)

    return data
end

function waitsegmentediono(tx, rx, dt, hbfcn, patch=nothing; pathstep=100e3)
    _, wpts = pathpts(tx, rx; dist=pathstep)
    geoaz = inverse(tx.longitude, tx.latitude, rx.longitude, rx.latitude).azi

    wvgs = Vector{HomogeneousWaveguide{Species}}(undef, length(wpts))
    for i in eachindex(wpts)
        wpt = wpts[i]
        
        ground = GROUND[LMPTools.get_groundcode(wpt.lat, wpt.lon)]
        bfield = igrf(geoaz, wpt.lat, wpt.lon, year(dt))

        h, b = hbfcn(wpt.lon, wpt.lat, dt)
        if !isnothing(patch)
            Δh, Δb = patch(wpt.lon, wpt.lat)
            h += Δh  # Δh is usually a negative value for EPP
            b += Δb
        end

        species = Species(QE, ME, z->waitprofile(z, h, b), electroncollisionfrequency)
        
        wvgs[i] = HomogeneousWaveguide(bfield, species, ground, wpt.dist)
    end

    wvg = SegmentedWaveguide(wvgs)

    gs = GroundSampler(range(tx, rx), Fields.Ez)
    propagate(wvg, tx, gs)
end

function waitbatchpropagate(paths, dt, hbfcn, patch=nothing; pathstep)
    amps = Vector{Float64}(undef, length(paths))
    phases = similar(amps)
    @showprogress for i in eachindex(paths)
        tx, rx = paths[i]
        
        _, a, p = waitsegmentediono(tx, rx, dt, hbfcn, patch; pathstep)
        
        amps[i] = a
        phases[i] = p
    end

    return amps, phases
end

"""
    truth(name, background, epp=nothing; force=false)

Generate simulated truth observations with realistic ionosphere profiles.

# Example

```julia
data = truth("obs_day1", day1(), epp1())
```
"""
function truth(name, background; force=false, paths=buildAVIDpaths())

    @unpack dt, pathstep, elonly, rng, σamp, σphase = background

    obs_fname = resdir(name*".jld2")
    if force || !isfile(obs_fname)
        obsamp, obsphase = batchpropagate(paths, dt; elonly, pathstep)
        jldsave(obs_fname; obsamp, obsphase)
    else
        f = jldopen(obs_fname, "r")
        obsamp, obsphase = f["obsamp"], f["obsphase"]
    end

    npaths = length(paths)
    data = KeyedArray(Array{Float64,3}(undef, 4, npaths, DATALENGTH);
        field=[:amp, :phase, :amp_noiseless, :phase_noiseless], path=pathname.(paths), t=1:DATALENGTH)
    data(:amp_noiseless) .= obsamp
    data(:phase_noiseless) .= obsphase
    data(:amp) .= obsamp .+ σamp.*randn(rng, npaths, DATALENGTH)
    data(:phase) .= obsphase .+ σphase.*randn(rng, npaths, DATALENGTH)

    return data
end

function segmentediono(tx, rx, gs, dt::DateTime; elonly::Bool, pathstep=100e3)
    z = 0:110
    h = z*1000

    _, wpts = pathpts(tx, rx; dist=pathstep)

    geoaz = inverse(tx.longitude, tx.latitude, rx.longitude, rx.latitude).azi

    if elonly
        wvgs = Vector{HomogeneousWaveguide{Species}}(undef, length(wpts))
    else
        wvgs = Vector{HomogeneousWaveguide{NTuple{5, Species}}}(undef, length(wpts))
    end

    for i in eachindex(wpts)
        wpt = wpts[i]
        
        ground = GROUND[LMPTools.get_groundcode(wpt.lat, wpt.lon)]
        bfield = igrf(geoaz, wpt.lat, wpt.lon, year(dt))

        background = chargeprofiles(wpt.lat, wpt.lon, z, dt)
        n1 = Interpolations.interpolate(h, background[:,1], FritschButlandMonotonicInterpolation())
        n2 = Interpolations.interpolate(h, background[:,2], FritschButlandMonotonicInterpolation())
        n3 = Interpolations.interpolate(h, background[:,3], FritschButlandMonotonicInterpolation())
        n4 = Interpolations.interpolate(h, background[:,4], FritschButlandMonotonicInterpolation())
        n5 = Interpolations.interpolate(h, background[:,5], FritschButlandMonotonicInterpolation())

        if elonly
            species = Species(QE, ME, n1, electroncollisionfrequency)
        else
            species = (
                Species(QE, ME, n1, electroncollisionfrequency),  # Ne
                Species(QE, 58000ME, n2, ioncollisionfrequency),  # N-
                Species(-QE, 120000ME, n3, ioncollisionfrequency),  # Nx+
                Species(QE, 120000ME, n4, ioncollisionfrequency),  # Nx-
                Species(-QE, 58000ME, n5, ioncollisionfrequency),  # N+
            )
        end

        wvgs[i] = HomogeneousWaveguide(bfield, species, ground, wpt.dist)
    end

    wvg = SegmentedWaveguide(wvgs)

    propagate(wvg, tx, gs)
end

function segmentediono(tx, rx, dt::DateTime; elonly::Bool, pathstep=100e3)
    gs = GroundSampler(range(tx, rx), Fields.Ez)
    segmentediono(tx, rx, gs, dt; elonly, pathstep)
end

function batchpropagate(paths, dt; elonly, pathstep)
    amps = Vector{Float64}(undef, length(paths))
    phases = similar(amps)
    @showprogress for i in eachindex(paths)
        tx, rx = paths[i]
        
        _, a, p = segmentediono(tx, rx, dt; elonly, pathstep)
        
        amps[i] = a
        phases[i] = p
    end

    return amps, phases
end
