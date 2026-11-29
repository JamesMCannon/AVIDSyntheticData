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

# Projection helpers — mirrors MVIA definitions exactly
wgs84() = "+proj=longlat +datum=WGS84 +no_defs"
esri_102010() = "ESRI:102010"

function build_xygrid(west, east, south, north,
                      fromproj=wgs84(), toproj=esri_102010(); dr=300e3)
    trans = Proj.Transformation(fromproj, toproj)
    pts = [trans(west, north), trans(east, north), trans(west, south), trans(east, south)]
    xmin, xmax = extrema(getindex.(pts, 1))
    ymin, ymax = extrema(getindex.(pts, 2))
    x_grid = range(xmin - 2dr, xmax + 2dr; step=dr)
    y_grid = range(ymin - 2dr, ymax + 2dr; step=dr)
    return x_grid, y_grid
end

function densify(x_grid, y_grid)
    return reshape(reinterpret(Float64, [(x, y) for x in x_grid for y in y_grid]), 2, :)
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
        Transmitter{VerticalDipole}(TRANSMITTER[:NLK].name, 48.20328, −121.91567, TRANSMITTER[:NLK].antenna, TRANSMITTER[:NLK].frequency,240e3),    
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
    buildreducedAVIDpaths()

Return a vector of `(Transmitter, Receiver)` propagation paths from the Array for VLF Imaging of the D-region (AVID).
"""
function buildreducedAVIDpaths()
    transmitters = [
        Transmitter{VerticalDipole}(TRANSMITTER[:NLK].name, 48.20328, −121.91567, TRANSMITTER[:NLK].antenna, TRANSMITTER[:NLK].frequency,240e3),     
        Transmitter{VerticalDipole}(TRANSMITTER[:NML].name, TRANSMITTER[:NML].latitude, TRANSMITTER[:NML].longitude, TRANSMITTER[:NML].antenna, TRANSMITTER[:NML].frequency, 235e3)
    ]
    receivers = [
        Receiver("WHI", 60.751, -135.101, 0.0, VerticalDipole()),
        Receiver("RAB", 58.222, -103.680, 0.0, VerticalDipole()),
        Receiver("FSM", 60.026, -111.931, 0.0, VerticalDipole()),
        Receiver("CAL", 51.654, -128.133, 0.0, VerticalDipole()),
        Receiver("FSI", 61.757, -121.229, 0.0, VerticalDipole()),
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
        Transmitter{VerticalDipole}(TRANSMITTER[:NLK].name, 48.20328, −121.91567, TRANSMITTER[:NLK].antenna, TRANSMITTER[:NLK].frequency,240e3),    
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
        Receiver("ED", 53.147, -113.343, 0.0, VerticalDipole())
    ]
    paths = [(tx, rx) for tx in transmitters for rx in receivers]

    return paths
end

"""
    pathpts(tx, rx; dist=100e3) → (line, wpts)

Return a `GeodesicLine` and waypoints `wpts` at the starts of `max(1, floor(d/dist))`
equal-length segments from `tx` to `rx`.
"""
function pathpts(tx, rx; dist=100e3)
    line = GeodesicLine(tx, rx)
    n = max(1, floor(Int, line.s13/dist))
    wpts = waypoints(line; n=n+1)[1:end-1]

    return line, wpts
end

"""
    segmentmids(line, wpts) → mids

Points along `line` midway between each waypoint in `wpts` and the next; the last segment
ends at the end of `line`.
"""
function segmentmids(line, wpts)
    mids = similar(wpts)
    for i in eachindex(wpts)
        stop = i < lastindex(wpts) ? wpts[i+1].dist : line.s13
        mids[i] = forward(line, (wpts[i].dist + stop)/2)
    end
    return mids
end

"""
    bearing(pt) → az

Forward azimuth (°) of the geodesic at `pt`, a point returned by `forward` or `waypoints`.
"""
bearing(pt) = mod(pt.baz, 360) - 180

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

"GaussianRegion used to represent EPP patches."
struct GaussianRegion
    peak::Float64
    x0::Float64
    y0::Float64
    σx²::Float64
    σy²::Float64
    θ::Float64  # rad, rotation CW
    p::Float64
end
GaussianRegion(peak, x0, y0, σx²,σy², θ) = GaussianRegion(peak, x0, y0, σx², σy², θ, 1)

function (r::GaussianRegion)(x, y)
    x0, y0 = r.x0, r.y0
    θ, σx², σy² = r.θ, r.σx², r.σy²
    p = r.p

    s, c = sincos(θ)
    s², c² = s^2, c^2
    s2θ = sin(2θ)

    a = c²/(2σx²) + s²/(2σy²)
    b = -s2θ/(4σx²) + s2θ/(4σy²)
    c = s²/(2σx²) + c²/(2σy²)

    f = r.peak*exp(-(a*(x - x0)^2 + 2b*(x - x0)*(y - y0) + c*(y - y0)^2)^p)

    return f
end

"""
    waittruth(name, background, epp=nothing; force=false)

Generate simulated truth observations when the truth ionosphere has a Wait and Spies
exponential profile.
"""
function waittruth(name, background, epp=nothing; force=false, paths=buildAVIDpaths())
    @unpack dt, pathstep, hbfcn, rng, σamp, σphase = background

    obs_fname = resdir(name*".jld2")
    modesfile = resdir(name*"_modes.jld2")
    if force || !isfile(obs_fname)
        if isnothing(epp)
            obsamp, obsphase = waitbatchpropagate(paths, dt, hbfcn; pathstep, modesfile)
        else
            @unpack patch = epp
            obsamp, obsphase = waitbatchpropagate(paths, dt, hbfcn, patch; pathstep, modesfile)
        end

        jldsave(obs_fname; obsamp, obsphase, components=collect(FIELDCOMPONENTS))
    else
        f = jldopen(obs_fname, "r")
        obsamp, obsphase = f["obsamp"], f["obsphase"]
    end

    npaths = length(paths)
    ncomp  = length(FIELDCOMPONENTS)
    data = KeyedArray(Array{Float64,4}(undef, 4, npaths, ncomp, DATALENGTH);
        field=[:amp, :phase, :amp_noiseless, :phase_noiseless],
        path=pathname.(paths),
        component=collect(FIELDCOMPONENTS),
        t=1:DATALENGTH)
    data(:amp_noiseless)   .= obsamp     # obsamp is (npaths, ncomp); broadcasts over t
    data(:phase_noiseless) .= obsphase
    data(:amp)   .= obsamp   .+ σamp.*randn(rng, npaths, ncomp, DATALENGTH)
    data(:phase) .= obsphase .+ σphase.*randn(rng, npaths, ncomp, DATALENGTH)

    return data
end

function waitsegmentedwaveguide(tx, rx, dt, hbfcn, patch=nothing; pathstep=100e3)
    line, wpts = pathpts(tx, rx; dist=pathstep)
    mids = segmentmids(line, wpts)

    wvgs = Vector{HomogeneousWaveguide{Species}}(undef, length(wpts))
    for i in eachindex(wpts)
        lat, lon = mids[i].lat, mids[i].lon

        ground = GROUND[LMPTools.get_groundcode(lat, lon)]
        bfield = igrf(bearing(mids[i]), lat, lon, year(dt))

        h, b = hbfcn(lon, lat, dt)
        if !isnothing(patch)
            Δh, Δb = patch(lon, lat)
            h += Δh  # Δh is usually a negative value for EPP
            b += Δb
        end

        species = Species(QE, ME, z->waitprofile(z, h, b), electroncollisionfrequency)

        wvgs[i] = HomogeneousWaveguide(bfield, species, ground, wpts[i].dist)
    end

    return SegmentedWaveguide(wvgs)
end

waitsegmentediono(tx, rx, dt, hbfcn, patch=nothing; pathstep=100e3) =
    propagate(waitsegmentedwaveguide(tx, rx, dt, hbfcn, patch; pathstep), tx,
              GroundSampler(range(tx, rx), Fields.EH))

function waitbatchpropagate(paths, dt, hbfcn, patch=nothing; pathstep, modesfile)
    wvgs = [waitsegmentedwaveguide(tx, rx, dt, hbfcn, patch; pathstep) for (tx, rx) in paths]
    return truthfields(paths, wvgs; modesfile)
end

"""
    truth(name, background, epp=nothing; force=false)

Generate simulated truth observations with realistic ionosphere profiles.

# Example

```julia
data = truth("obs_day1", day1(), epp1())
```
"""
function truth(name, background, epp=nothing; force=false, paths=buildAVIDpaths(), ramp=nothing, minflux=0.0, resume=false)

    @unpack dt, pathstep, elonly, rng, σamp, σphase = background
    isnothing(ramp) || isnothing(epp) || (name *= "_ramp")

    obs_fname = resdir(name*".jld2")
    modesfile = resdir(name*"_modes.jld2")

    if force || !isfile(obs_fname)
        if isnothing(epp)
            obsamp, obsphase = batchpropagate(paths, dt; elonly, pathstep, modesfile)
        elseif isnothing(ramp)
            @unpack patch, ee = epp
            obsamp, obsphase = batchpropagate(paths, dt, patch, ee; elonly, pathstep, modesfile)
        else
            @unpack patch, ee = epp
            obsamp, obsphase = rampbatchpropagate(paths, dt, patch, ee, ramp; elonly, pathstep, minflux, name, resume)
        end
        jldsave(obs_fname; obsamp, obsphase, components=collect(FIELDCOMPONENTS))
    else
        f = jldopen(obs_fname, "r")
        obsamp, obsphase = f["obsamp"], f["obsphase"]
    end

    
    npaths = length(paths)
    ncomp  = length(FIELDCOMPONENTS)
    data = KeyedArray(Array{Float64,4}(undef, 4, npaths, ncomp, DATALENGTH);
        field=[:amp, :phase, :amp_noiseless, :phase_noiseless],
        path=pathname.(paths),
        component=collect(FIELDCOMPONENTS),
        t=1:DATALENGTH)
    data(:amp_noiseless)   .= obsamp     # obsamp is (npaths, ncomp); broadcasts over t
    data(:phase_noiseless) .= obsphase
    data(:amp)   .= obsamp   .+ σamp.*randn(rng, npaths, ncomp, DATALENGTH)
    data(:phase) .= obsphase .+ σphase.*randn(rng, npaths, ncomp, DATALENGTH)

    return data
end

"Linear EPP ramp: flux scale t/DATALENGTH at sample t."
linearramp(t) = t/DATALENGTH

"Whether each segment of the `tx`–`rx` path has scaled EPP flux above `minflux` at its midpoint."
function perturbedsegments(tx, rx, patch; pathstep, scale, minflux)
    line, wpts = pathpts(tx, rx; dist=pathstep)
    return [scale*patch(m.lon, m.lat) > minflux for m in segmentmids(line, wpts)]
end

"Whether the segment at `mid` takes the EPP-perturbed profile at flux scale `scale`."
isperturbed(mid, patch, ee, scale, minflux) =
    !isnothing(patch) && !isnothing(ee) && scale*patch(mid.lon, mid.lat) > minflux

"""
    waveguidesegment(mid, dist, dt, patch=nothing, ee=nothing; elonly, scale=1.0, minflux=-Inf)

`HomogeneousWaveguide` starting at `dist` with ground, magnetic field and charge profiles
evaluated at segment midpoint `mid`.
"""
function waveguidesegment(mid, dist, dt::DateTime, patch=nothing, ee=nothing; elonly::Bool,
                          scale=1.0, minflux=-Inf)
    z = 0:110
    h = z*1000

    ground = GROUND[LMPTools.get_groundcode(mid.lat, mid.lon)]
    bfield = igrf(bearing(mid), mid.lat, mid.lon, year(dt))

    if isperturbed(mid, patch, ee, scale, minflux)
        flux = scale*patch(mid.lon, mid.lat)
        local profiles
        try
            _, profiles = chargeprofiles(flux, mid.lat, mid.lon, ee, z, dt)
        catch e
            @warn "chargeprofiles failed at midpoint ($(mid.lat), $(mid.lon)) flux=$flux, falling back to background" exception=e
            profiles = chargeprofiles(mid.lat, mid.lon, z, dt)
        end
    else
        profiles = chargeprofiles(mid.lat, mid.lon, z, dt)
    end
    n = [Interpolations.interpolate(h, profiles[:, k], FritschButlandMonotonicInterpolation()) for k in 1:5]

    species = elonly ? Species(QE, ME, n[1], electroncollisionfrequency) : (
        Species(QE, ME, n[1], electroncollisionfrequency),  # Ne
        Species(QE, 58000ME, n[2], ioncollisionfrequency),  # N-
        Species(-QE, 120000ME, n[3], ioncollisionfrequency),  # Nx+
        Species(QE, 120000ME, n[4], ioncollisionfrequency),  # Nx-
        Species(-QE, 58000ME, n[5], ioncollisionfrequency),  # N+
    )
    return HomogeneousWaveguide(bfield, species, ground, dist)
end

function segmentedwaveguide(tx, rx, dt::DateTime, patch=nothing, ee=nothing; elonly::Bool, pathstep=100e3,
                            scale=1.0, minflux=-Inf)
    line, wpts = pathpts(tx, rx; dist=pathstep)
    mids = segmentmids(line, wpts)
    S = elonly ? Species : NTuple{5, Species}
    wvgs = Vector{HomogeneousWaveguide{S}}(undef, length(wpts))
    for i in eachindex(wpts)
        wvgs[i] = waveguidesegment(mids[i], wpts[i].dist, dt, patch, ee; elonly, scale, minflux)
    end
    return SegmentedWaveguide(wvgs)
end

segmentediono(tx, rx, gs, dt::DateTime, patch=nothing, ee=nothing; elonly::Bool, pathstep=100e3) =
    propagate(segmentedwaveguide(tx, rx, dt, patch, ee; elonly, pathstep), tx, gs)

function segmentediono(tx, rx, dt::DateTime, patch=nothing, ee=nothing; elonly::Bool, pathstep=100e3)
    gs = GroundSampler(range(tx, rx), Fields.EH)
    segmentediono(tx, rx, gs, dt, patch, ee; elonly, pathstep)
end

function batchpropagate(paths, dt, patch=nothing, ee=nothing; elonly, pathstep, modesfile)
    wvgs = [segmentedwaveguide(tx, rx, dt, patch, ee; elonly, pathstep) for (tx, rx) in paths]
    return truthfields(paths, wvgs; modesfile)
end
"Rebuild `truthfields`' per-alignment, per-segment search results from a modes file."
function loadfound(f)
    R, S, P, L = f["roots"], f["status"], f["poles"], f["pairlog"]
    return [[(; roots=R[a][k], status=Symbol.(S[a][k]), poles=P[a][k], nraw=0,
              pairlog=[(p, Symbol(s)) for (p, s) in L[a][k]]) for k in eachindex(R[a])]
            for a in eachindex(R)]
end
"Path of the modes file for sample `t` of the ramp run `name`."
rampmodesfile(name, t) = resdir(name*"_modes_t$(t).jld2")

"Load `(amps, phases, found)` of one ramp sample from `modesfile`, checking it matches this run."
function loadrampstep(modesfile, paths, mask, scale; withfound=false)
    jldopen(modesfile, "r") do f
        f["paths"] == pathname.(paths) && f["reused"] == mask &&
            (!haskey(f, "scale") || f["scale"] == scale) ||
            error("$modesfile does not match this run; delete it or set resume=false")
        f["amps"][:, :, end], f["phases"][:, :, end], withfound ? loadfound(f) : nothing
    end
end

"""
    rampbatchpropagate(paths, dt, patch, ee, ramp; elonly, pathstep, minflux, name, resume=false,
                       steps=1:DATALENGTH) → (amps, phases)

Truth fields of size (path, component, t) with the EPP flux scaled by `ramp(t)`, computed for the
samples in `steps`; other samples are NaN. Segments whose scaled flux is ≤ `minflux` at both t and
t = 1 use the background profile and reuse the t = 1 mode search, read from `<name>_modes_t1.jld2`
when t = 1 is not in `steps`. Mode results are written to `<name>_modes_t<t>.jld2`. With
`resume = true`, a sample whose modes file exists and matches this run is loaded from it.
"""
function rampbatchpropagate(paths, dt, patch, ee, ramp; elonly, pathstep, minflux, name, resume=false,
                            steps=1:DATALENGTH)
    amps = fill(NaN, length(paths), length(FIELDCOMPONENTS), DATALENGTH)
    phases = similar(amps)
    perturbed(scale) = reduce(vcat, [perturbedsegments(tx, rx, patch; pathstep, scale, minflux) for (tx, rx) in paths])
    pert1 = perturbed(ramp(1))
    found1 = nothing
    for t in steps
        scale = ramp(t)
        modesfile = rampmodesfile(name, t)
        mask = t == 1 ? falses(length(pert1)) : .!perturbed(scale) .& .!pert1
        if resume && isfile(modesfile)
            a, p, found = loadrampstep(modesfile, paths, mask, scale; withfound=(t == 1))
            @info "EPP ramp sample loaded" t scale modesfile
        else
            if t > 1 && isnothing(found1)
                file1 = rampmodesfile(name, 1)
                isfile(file1) || error("sample t = $t reuses the t = 1 mode search; compute t = 1 first ($file1 not found)")
                _, _, found1 = loadrampstep(file1, paths, falses(length(pert1)), ramp(1); withfound=true)
            end
            @info "EPP ramp sample" t scale
            wvgs = [segmentedwaveguide(tx, rx, dt, patch, ee; elonly, pathstep, scale, minflux) for (tx, rx) in paths]
            reuse = t == 1 ? nothing : (found=found1, mask=mask)
            a, p, found = truthfields(paths, wvgs; modesfile, reuse, extra=(; t, scale))
        end
        amps[:, :, t] = a
        phases[:, :, t] = p
        t == 1 && (found1 = found)
    end
    return amps, phases
end

const FIELD_TOL = (amp=0.015, phase=0.15, stokes=0.0019)  # dB, degrees, normalized Stokes
const CHECKED_COMPONENTS = ("Ez", "Hy")

"""
    phasediff(a, b; deg=false)

Compute the smallest angle `a - b` in radians if `deg=false`, otherwise degrees.
Copied verbatim from ModifiedVLFInversionAlgorithms `utils.jl`.
"""
function phasediff(a, b; deg=false)
    if isnan(a) || isnan(b)
        # possible Julia bug: mod2pi(NaN) returns a number
        return NaN
    end
    
    if deg
        a, b = deg2rad(a), deg2rad(b)
    end

    d = mod2pi(a) - mod2pi(b)
    d = mod2pi(d + π) - π

    if deg
        d = rad2deg(d)
    end

    return d
end

"""
    polarization_s2s3(amp_y, phase_y, amp_x, phase_x) → (s2, s3)

Normalized-Stokes coordinates of ρ = Hx/Hy. Copied verbatim from
ModifiedVLFInversionAlgorithms `forwardmodel.jl`, which is the source of truth for
the convention.
"""
function polarization_s2s3(amp_y, phase_y, amp_x, phase_x)
    r = exp10((amp_x - amp_y)/20)
    Δψ = phasediff(phase_x, phase_y)
    denom = 1 + r^2
    return 2r*cos(Δψ)/denom, 2r*sin(Δψ)/denom
end

"s₂ and s₃ (path × variant) from LMP-order amplitudes and phases, using `polarization_s2s3`."
function stokes23(amps, phases)
    ix, iy = findfirst(==("Hx"), FIELDCOMPONENTS), findfirst(==("Hy"), FIELDCOMPONENTS)
    s = polarization_s2s3.(amps[:, iy, :], phases[:, iy, :], amps[:, ix, :], phases[:, ix, :])
    return first.(s), last.(s)
end
"""
    fieldvariants(wvg, tx, rx, found; params=LMPParams()) → (amps, phases, merged, warnings)

Receiver fields (component × variant) of `wvg` from each alignment's root sets in `found`
(`found[a][j]` for segment `j`) and from their union, and the union for each segment.
"""
function fieldvariants(wvg, tx, rx, found; params=LMPParams())
    merged = [TruthModes.mergeroots([f[j] for f in found]) for j in eachindex(found[1])]
    sets = [[[f[j].roots for j in eachindex(f)] for f in found]; [[m.roots for m in merged]]]
    gs = GroundSampler(range(tx, rx), Fields.EH)
    amps = Matrix{Float64}(undef, length(FIELDCOMPONENTS), length(sets))
    phases = similar(amps)
    logger = TruthModes.WarnLogger()
    with_logger(logger) do
        for (v, modes) in enumerate(sets)
            _, amp, ph = TruthModes.segmentedpropagate(wvg, tx, gs, modes; params)
            amps[:, v] = vec(amp)
            phases[:, v] = vec(ph)
        end
    end
    return amps, phases, merged, logger.counts
end

"""
    savetruth(modesfile, paths, segs, distances, found, merged, amps, phases; seconds, warnings,
              fieldwarnings, reused, alignments, extra=(;)) → (amps, phases)

Compare each alignment's fields with the union and report differences above `FIELD_TOL`,
summarize the search, write `modesfile`, and return the union fields (path × component).
"""
function savetruth(modesfile, paths, segs, distances, found, merged, amps, phases;
                   seconds, warnings, fieldwarnings, reused, alignments, extra=(;))
    for i in eachindex(paths)
        isempty(fieldwarnings[i]) || @warn "Warnings during field sum" path=pathname(paths[i]) counts=fieldwarnings[i]
    end

    Δamp = maximum(abs.(amps[:, :, 1:end-1] .- amps[:, :, end]); dims=3)[:, :, 1]
    Δphase = maximum(abs.(rad2deg.(rem2pi.(phases[:, :, 1:end-1] .- phases[:, :, end], RoundNearest)));
                     dims=3)[:, :, 1]
    s2, s3 = stokes23(amps, phases)
    Δs2 = maximum(abs.(s2[:, 1:end-1] .- s2[:, end]); dims=2)[:, 1]
    Δs3 = maximum(abs.(s3[:, 1:end-1] .- s3[:, end]); dims=2)[:, 1]
    checked = [findfirst(==(c), FIELDCOMPONENTS) for c in CHECKED_COMPONENTS]
    for i in eachindex(paths)
        for c in checked
            if Δamp[i, c] > FIELD_TOL.amp || Δphase[i, c] > FIELD_TOL.phase
                @warn "Truth fields differ between alignments" path=pathname(paths[i]) component=FIELDCOMPONENTS[c] Δamp=Δamp[i, c] Δphase=Δphase[i, c]
            end
        end
        if Δs2[i] > FIELD_TOL.stokes || Δs3[i] > FIELD_TOL.stokes
            @warn "Truth Stokes parameters differ between alignments" path=pathname(paths[i]) Δs2=Δs2[i] Δs3=Δs3[i]
        end
    end

    st = reduce(vcat, (m.status for m in merged))
    pl = reduce(vcat, ([last(x) for x in found[a][k].pairlog] for a in eachindex(alignments) for k in eachindex(segs)))
    @info "Truth mode search" segments=length(segs) roots=length(st) status=Dict(s => count(==(s), st) for s in unique(st)) paircheck=Dict(s => count(==(s), pl) for s in unique(pl)) onlyin=sum(m.onlyin for m in merged)

    jldsave(modesfile;
        paths=pathname.(paths), segments=segs, distance=distances,
        roots=[[found[a][k].roots for k in eachindex(segs)] for a in eachindex(alignments)],
        status=[[String.(found[a][k].status) for k in eachindex(segs)] for a in eachindex(alignments)],
        poles=[[found[a][k].poles for k in eachindex(segs)] for a in eachindex(alignments)],
        pairlog=[[[(p, String(s)) for (p, s) in found[a][k].pairlog] for k in eachindex(segs)] for a in eachindex(alignments)],
        mergedroots=[m.roots for m in merged], mergedstatus=[String.(m.status) for m in merged],
        onlyin=[m.onlyin for m in merged],
        seconds, warnings, fieldwarnings, reused=collect(reused),
        amps, phases, Δamp, Δphase, Δs2, Δs3, components=collect(FIELDCOMPONENTS), alignments=collect(alignments), extra...)

    return amps[:, :, end], phases[:, :, end]
end

"""
    truthfields(paths, wvgs; modesfile, params=LMPParams(), alignments=(0, 1)) → (amps, phases)

Search every segment once per alignment (threaded over segments), and return the receiver
fields from the union of the root sets. Fields from each alignment are compared with the union,
and any path and component differing by more than `FIELD_TOL` is reported. Roots, poles, pair
checks and field differences are written to `modesfile`.
"""
function truthfields(paths, wvgs; modesfile, params=LMPParams(), alignments=(0, 1), reuse=nothing, extra=(;))
    TruthModes.checkdmodal()
    segs = [(i, j) for i in eachindex(wvgs) for j in 1:length(wvgs[i])]
    regions = [TruthModes.truthregions(; alignment=a) for a in alignments]
    tasks = [(a, k) for a in eachindex(alignments) for k in eachindex(segs)]
    found = [Vector{Any}(undef, length(segs)) for _ in alignments]
    seconds = [zeros(length(segs)) for _ in alignments]
    warnings = [[Dict{String,Int}() for _ in segs] for _ in alignments]

    prog = Progress(length(tasks); desc="Mode search: ")
    reused = isnothing(reuse) ? falses(length(segs)) : reuse.mask
    length(reused) == length(segs) || throw(ArgumentError("reuse.mask must have one entry per segment"))
    Threads.@threads for t in tasks
        a, k = t
        if reused[k]
            found[a][k] = reuse.found[a][k]
        else
            i, j = segs[k]
            me = LongwaveModePropagator.PhysicalModeEquation(paths[i][1].frequency, wvgs[i][j])
            logger = TruthModes.WarnLogger()
            t0 = time()
            found[a][k] = with_logger(logger) do
                TruthModes.searchsegment(me; regions=regions[a], params)
            end
            seconds[a][k] = time() - t0
            warnings[a][k] = logger.counts
        end
        next!(prog)
    end
    for a in eachindex(alignments), k in eachindex(segs)
        isempty(warnings[a][k]) || @warn "Warnings during mode search" path=pathname(paths[segs[k][1]]) segment=segs[k][2] alignment=alignments[a] seconds=round(seconds[a][k]; digits=1) counts=warnings[a][k]
    end

    nc, nv = length(FIELDCOMPONENTS), length(alignments) + 1
    amps = Array{Float64}(undef, length(paths), nc, nv)
    phases = similar(amps)
    merged = Vector{Any}(undef, length(segs))
    fieldwarnings = [Dict{String,Int}() for _ in paths]
    prog = Progress(length(paths); desc="Fields: ")
    Threads.@threads for i in eachindex(paths)
        tx, rx = paths[i]
        ks = findall(s -> first(s) == i, segs)
        pamp, pphase, pmerged, pwarn = fieldvariants(wvgs[i], tx, rx,
            [[found[al][k] for k in ks] for al in eachindex(alignments)]; params)
        amps[i, :, :] = pamp
        phases[i, :, :] = pphase
        merged[ks] = pmerged
        fieldwarnings[i] = pwarn
        next!(prog)
    end

    obsamp, obsphase = savetruth(modesfile, paths, segs, [wvgs[i][j].distance for (i, j) in segs], found, merged,
                                 amps, phases; seconds, warnings, fieldwarnings, reused, alignments, extra)
    return obsamp, obsphase, found
end
const NE_Z = 0:110   # km

"Ne grid of `truth_Ne_grid`: `(x_grid, y_grid, lola)`, with `lola` (lon, lat) per point, y fastest."
function negridpoints()
    @unpack modelproj, west, east, south, north = common_simulation()
    x_grid, y_grid = build_xygrid(west, east, south, north, wgs84(), modelproj; dr=50e3)
    trans_back = Proj.Transformation(modelproj, wgs84())
    xy_dense = densify(x_grid, y_grid)
    lola = [trans_back(xy_dense[1, i], xy_dense[2, i]) for i in axes(xy_dense, 2)]
    return x_grid, y_grid, lola
end

"""
    neprofiles(lon, lat, dt, patch, ee, scales, mf) → Ne

Electron density [m⁻³] at `NE_Z` (altitude × scale) for each EPP flux scale in `scales`; the
EPP profile is used where the scaled flux exceeds `mf`. NaN outside the simulation bounds.
"""
function neprofiles(lon, lat, dt, patch, ee, scales, mf)
    @unpack west, east, south, north = common_simulation()
    Ne = fill(NaN, length(NE_Z), length(scales))
    (lon < west || lon > east || lat < south || lat > north) && return Ne
    for (s, scale) in enumerate(scales)
        flux = isnothing(patch) ? 0.0 : scale*patch(lon, lat)
        if !isnothing(patch) && !isnothing(ee) && flux > mf
            try
                _, perturbed = chargeprofiles(flux, lat, lon, ee, NE_Z, dt)
                Ne[:, s] = perturbed[:, 1]
            catch e
                @warn "chargeprofiles (EPP) failed at ($lat, $lon), using background" exception=e
                Ne[:, s] = chargeprofiles(lat, lon, NE_Z, dt)[:, 1]
            end
        else
            Ne[:, s] = chargeprofiles(lat, lon, NE_Z, dt)[:, 1]
        end
    end
    return Ne
end

"""
    truth_Ne_grid(name, background, epp=nothing; force=false, ramp=nothing, minflux=0.0)

Compute electron density Ne [m⁻³] vs altitude at every point of a 50 km grid in the
`esri_102010` projection over the `common_simulation()` bounds and save it to
`<name>[_ramp]_Ne_grid.jld2` with:
  - `x_grid`, `y_grid` — projected coordinates (m)
  - `z_km` — altitudes 0:110 km
  - `Ne_grid` — (ny, nx, nz), or (ny, nx, nz, t) with `ramp`; NaN outside the bounds
  - `lola` — (lon, lat) of each flattened grid point (y fastest)
  - `scales` — EPP flux scale of each sample
"""
function truth_Ne_grid(name, background, epp=nothing; force=false, ramp=nothing, minflux=0.0)
    isnothing(ramp) || isnothing(epp) || (name *= "_ramp")
    fname = resdir(name * "_Ne_grid.jld2")
    force || isfile(fname) && return jldopen(fname, "r") do f
        f["x_grid"], f["y_grid"], f["z_km"], f["Ne_grid"]
    end

    @unpack dt = background
    x_grid, y_grid, lola = negridpoints()
    nx, ny = length(x_grid), length(y_grid)
    scales = isnothing(ramp) ? [1.0] : ramp.(1:DATALENGTH)
    mf = isnothing(ramp) ? -Inf : minflux
    patch = isnothing(epp) ? nothing : epp.patch
    ee = isnothing(epp) ? nothing : epp.ee

    Ne_flat = Array{Float64}(undef, length(lola), length(NE_Z), length(scales))
    @showprogress "Ne grid" for i in eachindex(lola)
        Ne_flat[i, :, :] = neprofiles(lola[i]..., dt, patch, ee, scales, mf)
    end

    Ne_grid = reshape(Ne_flat, ny, nx, length(NE_Z), length(scales))
    isnothing(ramp) && (Ne_grid = dropdims(Ne_grid; dims=4))
    jldsave(fname; x_grid=collect(x_grid), y_grid=collect(y_grid), z_km=collect(NE_Z), Ne_grid, lola, scales)
    return x_grid, y_grid, NE_Z, Ne_grid
end