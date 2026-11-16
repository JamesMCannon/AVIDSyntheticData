"""
    TruthModes

Mode search for synthetic truth. Each segment is searched over a union of overlapping
RootsAndPoles regions. Every raw root is polished by damped Newton under tight integration.
Each pole in the near-axis band is tested for an unresolved root–pole pair: a winding ladder
detects the pair, and the first two contour moments of log F locate it.
"""
module TruthModes

using LinearAlgebra, Random, Logging
using LongwaveModePropagator
using LongwaveModePropagator: EigenAngle, PhysicalModeEquation
const LMP = LongwaveModePropagator

const REMAX = 89.99        # search boxes, degrees
const ROOT_REMAX = 89.9    # accepted roots, degrees (as in AVIDModes.TiledMesh)
const POLISHED = (:polished, :pair)
const PAIR_RADII = (1e-4, 3e-4, 1e-3, 3e-3)

const SOURCES = (:searchregion, :polish, :windingroot, :pairroot, :circle, :segmentedpropagate)

"Count warnings by first message line and by the TruthModes functions on the stack, instead of printing them."
struct WarnLogger <: AbstractLogger
    counts::Dict{String,Int}
end
WarnLogger() = WarnLogger(Dict{String,Int}())
Logging.min_enabled_level(::WarnLogger) = Logging.Warn
Logging.shouldlog(::WarnLogger, args...) = true
Logging.catch_exceptions(::WarnLogger) = true
function Logging.handle_message(l::WarnLogger, level, message, args...; kw...)
    chain = [string(f.func) for f in stacktrace() if f.func in SOURCES]
    src = isempty(chain) ? "other" : join(unique(chain), " < ")
    key = src * ": " * first(split(string(message), '\n'))
    l.counts[key] = get(l.counts, key, 0) + 1
    return nothing
end

struct SearchRegion
    re::Tuple{Float64,Float64}
    im::Tuple{Float64,Float64}
    maxadaptivenodes::Int
    maxnodes::Int
    seed::Int
end
SearchRegion(re, im, budget; seed=1) =
    SearchRegion(Float64.(re), Float64.(im), budget[1], budget[2], seed)

"""
    truthregions(; alignment=0) → Vector{SearchRegion}

Boxes in degrees (an `im` bottom of `-Inf` is the overflow-safe bottom): two offset bases, C6,
four offset tip boxes to about −4°, and H84_8000, H82_2000, H79_4000 and HB_8000. A nonzero
`alignment` widens each finite box asymmetrically by 2–4% of its size, raises the top of each
base by 0.25° and changes every seed.
"""
function truthregions(; alignment=0)
    boxes = (
        ((0.0, REMAX),   (-Inf, 0.0),    (6000, 35000)),
        ((0.0, 89.95),   (-Inf, 0.4),    (6000, 35000)),
        ((70.0, 89.9),   (-10.0, 1.0),   (6000, 40000)),
        ((81.0, 89.9),   (-4.0, 1.0),    (6000, 40000)),
        ((80.6, 89.95),  (-4.3, 0.8),    (6000, 40000)),
        ((81.4, 89.85),  (-3.85, 1.2),   (6000, 40000)),
        ((80.8, 89.92),  (-4.15, 0.9),   (6000, 40000)),
        ((83.9, 84.9),   (-1.15, -0.6),  (8000, 40000)),
        ((82.3, 82.65),  (-0.95, -0.65), (2000, 20000)),
        ((79.2, 80.1),   (-2.75, -0.75), (4000, 20000)),
        ((81.8, 85.2),   (-1.2, -0.4),   (8000, 40000)),
    )
    regions = SearchRegion[]
    for (k, (rb, ib, budget)) in enumerate(boxes)
        if alignment != 0
            w = rb[2] - rb[1]
            rb = (max(0.0, rb[1] - 0.04w), min(REMAX, rb[2] + 0.02w))
            h = ib[2] - ib[1]
            ib = isinf(ib[1]) ? (ib[1], ib[2] + 0.25) : (ib[1] - 0.03h, ib[2] + 0.02h)
        end
        push!(regions, SearchRegion(rb, ib, budget; seed=k + 1000alignment))
    end
    return regions
end

const SAFEBOTTOM = Dict{Tuple{Float64,Float64},Float64}()
const SAFELOCK = ReentrantLock()

function safebottom(frequency; params=LMPParams(), margin=20.0, step=0.1)
    key = (frequency.f, params.earthradius)
    lock(SAFELOCK) do
        get!(SAFEBOTTOM, key) do
            mesh = LMP.defaultmesh(frequency)
            remin, remax = extrema(real, mesh)
            imin = minimum(imag, mesh)
            limit = log(floatmax(Float64)) - margin
            K = LMP.pow23(frequency.k/(2/params.earthradius))
            growth(θ) = (2/3)*imag((K*LMP.referencetoground(EigenAngle(θ); params).cos²θ)^(3/2))
            res = range(remin, remax; length=901)
            for imθ in range(0.0, imin; step=-deg2rad(step))
                any(re -> growth(complex(re, imθ)) ≥ limit, res) && return rad2deg(imθ + deg2rad(step))
            end
            return rad2deg(imin)
        end
    end
end

function regionpoints(r::SearchRegion, frequency; params)
    lo = isinf(r.im[1]) ? safebottom(frequency; params) : r.im[1]
    re, ib = deg2rad.(r.re), (deg2rad(lo), deg2rad(r.im[2]))
    return ComplexF64[complex(re[1], ib[1]), complex(re[1], ib[2]),
                      complex(re[2], ib[1]), complex(re[2], ib[2])]
end

function searchregion(me, r::SearchRegion; params, tol)
    pts = regionpoints(r, me.frequency; params)
    fp = LMP.FinderParams(tol=tol, maxadaptivenodes=r.maxadaptivenodes, maxnodes=r.maxnodes, numtasks=1)
    p = LMPParams(params; finderparams=fp)
    f = θ -> LMP.solvemodalequation(θ, me; params=p)
    Random.seed!(r.seed)
    roots, poles = with_logger(NullLogger()) do
        LMP.RootsAndPoles.rootsandpoles(f, LMP.RootsAndPoles.ComplexMesh(pts), fp)
    end
    remax = deg2rad(REMAX)
    return filter(x -> imag(x) < 0 && 0 ≤ real(x) ≤ remax, roots),
           filter(x -> 0 ≤ real(x) ≤ remax, poles)
end

tightparams(params) =
    LMPParams(params; integrationparams=LMP.IntegrationParams(params.integrationparams; solver=LMP.Vern7(), tolerance=1e-9))

"Damped Newton: a step is accepted only if it reduces |F|, otherwise it is halved."
function polish(me, θ0; params, maxit=20, xtol=1e-8, maxstep=5e-4)
    θ = θ0
    try
        for _ in 1:maxit
            dF, R, Rg = LMP.solvedmodalequation(θ, me; params)
            F = LMP.modalequation(R, Rg)
            δ = F/dF
            isfinite(δ) || return θ0, false
            abs(δ) < xtol && return θ - δ, true
            t = 1.0
            θn = θ - δ
            while !(abs(LMP.solvemodalequation(θn, me; params)) < abs(F))
                t /= 2
                t*abs(δ) < xtol && return θ0, false
                θn = θ - t*δ
            end
            θ = θn
            abs(θ - θ0) > maxstep && return θ0, false
        end
    catch err
        err isa InterruptException && rethrow()
    end
    return θ0, false
end

"Samples of F on a circle, doubling `n` until no step in arg F exceeds π/2. Returns (z, f, winding)."
function circle(me, c, ρ; params, n=64, nmax=256)
    while true
        z = [c + ρ*cis(2π*(k - 1)/n) for k in 1:n]
        f = map(z) do x
            try LMP.solvemodalequation(x, me; params) catch; complex(NaN) end
        end
        all(isfinite, f) || return z, f, NaN
        Δ = [angle(f[mod1(k + 1, n)]/f[k]) for k in 1:n]
        maximum(abs, Δ) ≤ π/2 && return z, f, sum(Δ)/2π
        n ≥ nmax && return z, f, NaN
        n *= 2
    end
end

"""
    moments(z, f, c) → (m1, m2)

For zero net winding, m1 = −(1/2πi)∮ log F dz = r − p and
m2 = −(2/2πi)∮ (z − c) log F dz = (r − c)² − (p − c)².
"""
function moments(z, f, c)
    n = length(z)
    Δ = [angle(f[k + 1]/f[k]) for k in 1:n-1]
    L = log.(abs.(f)) .+ im .* (angle(f[1]) .+ [0.0; cumsum(Δ)])
    dz = im .* (z .- c) .* (2π/n)
    return -sum(L .* dz)/(2π*im), -2*sum((z .- c) .* L .* dz)/(2π*im)
end

"""
    pairroot(me, p; params, tight, radii=PAIR_RADII) → (θ or nothing, status)

At the smallest radius in `radii` where the winding about pole `p` is 0, take the separation d
from the first moment, then recover the root and pole from the n and n/2 moments on a circle
of radius max(2.5d, ρ) about `p` and polish the root.
"""
function pairroot(me, p; params, tight, radii=PAIR_RADII)
    for ρ in radii
        real(p) + ρ ≤ deg2rad(REMAX) || return nothing, :edge
        z, f, w = circle(me, p, ρ; params)
        isfinite(w) || return nothing, :unresolved
        wr = round(Int, w)
        wr == -1 && continue
        wr == 0 || return nothing, :ambiguous
        m1, m2 = moments(z, f, p)
        d0 = abs(m1)
        d0 > 1e-3ρ || return nothing, :empty

        ρm = max(2.5d0, ρ)
        if ρm > ρ
            real(p) + ρm ≤ deg2rad(REMAX) || return nothing, :edge
            z, f, w = circle(me, p, ρm; params)
            (isfinite(w) && round(Int, w) == 0) || return nothing, :ambiguous
            m1, m2 = moments(z, f, p)
        end
        h1, h2 = moments(z[1:2:end], f[1:2:end], p)
        d = abs(m1)
        r, q = p + (m2/m1 + m1)/2, p + (m2/m1 - m1)/2
        rh = p + (h2/h1 + h1)/2
        (abs(r - rh) < d/10 && abs(q - p) < ρm) || return nothing, :moments

        θ, ok = polish(me, r; params=tight)
        ok && abs(θ - r) < d/4 && return θ, :pair
        return nothing, :unpolished
    end
    return nothing, :none
end

function windingroot(me, θ0, ρ; params)
    _, _, w = circle(me, θ0, ρ; params)
    return isfinite(w) && round(Int, w) == 1
end

mergeradius(s, t) = s in POLISHED && t in POLISHED ? 1e-6 : 2e-4
acceptable(θ) = imag(θ) < 0 && real(θ) ≤ deg2rad(ROOT_REMAX)

function addroot!(roots, status, θ, s)
    acceptable(θ) || return false
    for i in eachindex(roots)
        if abs(roots[i] - θ) < mergeradius(s, status[i])
            if s in POLISHED && !(status[i] in POLISHED)
                roots[i], status[i] = θ, s
            end
            return false
        end
    end
    push!(roots, θ); push!(status, s)
    return true
end

function dedupe(x, r)
    out = ComplexF64[]
    for v in x
        any(y -> abs(y - v) < r, out) || push!(out, v)
    end
    return out
end

"""
    searchsegment(me; regions, params=LMPParams(), tol=3e-5, band=(69.0, -4.0), filter_radius=3e-4)

Roots of one segment with a status per root: `:polished`, `:pair` (found by the pair check
and polished) or `:winding` (unconverged, winding +1 at `filter_radius`, no pole within it).
Unconverged roots with a pole within `filter_radius` are passed to the pair check together 
with every pole in the band Re ≥ band[1]°, Im ≥ band[2]°.
"""
function searchsegment(me::PhysicalModeEquation; regions, params=LMPParams(), tol=3e-5,
                       band=(69.0, -4.0), filter_radius=3e-4)
    tight = tightparams(params)
    raw, poles = ComplexF64[], ComplexF64[]
    for r in regions
        x, p = searchregion(me, r; params, tol)
        append!(raw, x)
        append!(poles, p)
    end
    poles = dedupe(poles, 1e-4)

    roots, status, unconverged = ComplexF64[], Symbol[], ComplexF64[]
    for θ0 in raw
        θ, ok = polish(me, θ0; params=tight)
        ok ? addroot!(roots, status, θ, :polished) : push!(unconverged, θ0)
    end

    candidates = filter(p -> real(p) ≥ deg2rad(band[1]) && imag(p) ≥ deg2rad(band[2]), poles)
    for θ0 in unconverged
        any(x -> abs(x - θ0) < 2e-4, roots) && continue
        near = filter(p -> abs(p - θ0) < filter_radius, poles)
        if isempty(near)
            windingroot(me, θ0, filter_radius; params) && addroot!(roots, status, θ0, :winding)
        else
            append!(candidates, near)
        end
    end

    pairlog = Tuple{ComplexF64,Symbol}[]
    for p in dedupe(candidates, 1e-4)
        θ, s = pairroot(me, p; params, tight)
        push!(pairlog, (p, s))
        isnothing(θ) || addroot!(roots, status, θ, s)
    end
    return (; roots, status, poles, nraw=length(raw), pairlog)
end

foundin(θ, s, r) = any(i -> abs(r.roots[i] - θ) < mergeradius(s, r.status[i]), eachindex(r.roots))

"Union of the root sets of several `searchsegment` results, and the count found by only one of them."
function mergeroots(results)
    roots, status = ComplexF64[], Symbol[]
    for r in results, (θ, s) in zip(r.roots, r.status)
        addroot!(roots, status, θ, s)
    end
    onlyin = map(eachindex(results)) do a
        count(i -> !any(b -> b != a && foundin(results[a].roots[i], results[a].status[i], results[b]),
                        eachindex(results)),
              eachindex(results[a].roots))
    end
    return (; roots, status, onlyin)
end

"`propagate` for a `SegmentedWaveguide` with the modes of each segment given."
function segmentedpropagate(waveguide, tx, rx, modes; params=LMPParams(), unwrap=true)
    J = length(waveguide)
    H = typeof(params.wavefieldheights)
    wf = Vector{LMP.Wavefields{H}}(undef, J)
    adj = Vector{LMP.Wavefields{H}}(undef, J)
    for j in 1:J
        eas = EigenAngle.(modes[j])
        wf[j] = LMP.Wavefields(params.wavefieldheights, eas)
        adj[j] = LMP.Wavefields(params.wavefieldheights, eas)
        LMP.calculate_wavefields!(wf[j], adj[j], tx.frequency, waveguide[j],
                                  LMP.adjoint(waveguide[j]); params)
    end
    EE = LMP.fieldsum(waveguide, wf, adj, tx, rx; params)
    E = permutedims(EE)[:, LMP.index(rx.fieldcomponent)]
    length(E) == 1 && (E = only(E))
    amp, phase = LMP.amplitudephase(E)
    unwrap && LMP.unwrap!(phase)
    return E, amp, phase
end

"Throw unless `dmodalequation` is finite where Rg*R − I is exactly singular."
function checkdmodal()
    R, Rg = [1.0 0.0; 0.0 1.0], [1.0 0.0; 0.0 0.5]
    dF = try LMP.dmodalequation(R, R, Rg, R) catch; NaN end
    dF ≈ -1 || error("LongwaveModePropagator.dmodalequation is not finite at a singular Rg*R - I; " *
                     "use the fix-dmodalequation branch of the fork")
    return nothing
end

end