"""
Work queue for truth runs on shared clusters. Each distinct (segment waveguide, alignment) is one
search item and each distinct set of path fields is one field item; runs that share a waveguide
share its item. An item is claimed with `mkdir <dir>/claims/<key>`; its result is written to
`result.jls` in that directory before the `done` marker, so an interrupted task loses only the
items it was running.
"""

struct TruthRun
    name::String
    scenario::String
    background::NamedTuple
    eppname::String
    epp::Union{Nothing,NamedTuple}
    paths::Vector
    ts::Vector{Int}          # [0] for a single sample, 1:DATALENGTH for a ramp
    ramp::Union{Nothing,Function}
    minflux::Float64
    negrid::Bool             # also compute the truth Ne grid
end

runscale(r::TruthRun, t) = t == 0 ? 1.0 : r.ramp(t)
patchof(r::TruthRun) = isnothing(r.epp) ? nothing : r.epp.patch
eeof(r::TruthRun) = isnothing(r.epp) ? nothing : r.epp.ee

const GEOMETRY = Dict{Tuple{String,Float64},Any}()
const GEOMETRY_LOCK = ReentrantLock()
# chargeprofiles initializes SpaceIndices on first use and reads ground data; build waveguides serially
const PROFILE_LOCK = ReentrantLock()

function pathgeometry(tx, rx, pathstep)
    lock(GEOMETRY_LOCK) do
        get!(GEOMETRY, (pathname((tx, rx)), Float64(pathstep))) do
            line, wpts = pathpts(tx, rx; dist=pathstep)
            (; wpts, mids=segmentmids(line, wpts))
        end
    end
end

const NEGRID = Ref{Any}(nothing)
negrid() = lock(PROFILE_LOCK) do
    isnothing(NEGRID[]) && (NEGRID[] = negridpoints())
    NEGRID[]
end

"Flux scales and minimum flux of run `r`'s Ne grid, as `truth_Ne_grid` sets them."
nescales(r::TruthRun) = isnothing(r.ramp) ? ([1.0], -Inf) : (r.ramp.(1:DATALENGTH), r.minflux)

nekey(r::TruthRun, ix) = "$(r.scenario)~$(isnothing(r.epp) ? "bg" : r.eppname)~" *
    "$(isnothing(r.ramp) ? "single" : "ramp")~mf$(last(nescales(r)))~ne~x$(ix)"

"""
    pathkeys(r, t, tx, rx; alignments=(0, 1)) → (seg, fieldkey, tags)

Search item keys (segment × alignment), the field item key and the per-segment tags (`"bg"`
or `"<epp>@<scale>"`) of path `tx`–`rx` in run `r` at sample `t`.
"""
function pathkeys(r::TruthRun, t, tx, rx; alignments=(0, 1))
    g = pathgeometry(tx, rx, r.background.pathstep)
    pn = pathname((tx, rx))
    scale = runscale(r, t)
    tags = [isperturbed(m, patchof(r), eeof(r), scale, r.minflux) ? "$(r.eppname)@$(scale)" : "bg" for m in g.mids]
    seg = ["$(r.scenario)~$(tags[j])~$(pn)~$(j)~a$(a)" for j in eachindex(tags), a in alignments]
    pert = filter(!=("bg"), tags)
    fieldkey = isempty(pert) ? "$(r.scenario)~bg~$(pn)~fields" :
                               "$(r.scenario)~$(first(pert))~mf$(r.minflux)~$(pn)~fields"
    return seg, fieldkey, tags
end

struct QueueItem
    key::String
    kind::Symbol             # :search, :negrid or :field
    run::Int                 # first run that uses the item
    t::Int
    path::Int                # path index, or grid column for :negrid
    segment::Int             # 0 unless :search
    alignment::Int           # -1 unless :search
    deps::Vector{String}     # search keys a :field item needs
end

"Distinct items of `runs`: search items in run order, then Ne grid columns, then field items."
function queueitems(runs; alignments=(0, 1))
    search, negrids, fields = QueueItem[], QueueItem[], QueueItem[]
    seen = Set{String}()
    for (ri, r) in enumerate(runs)
        for t in r.ts, (pi, (tx, rx)) in enumerate(r.paths)
            seg, fkey, _ = pathkeys(r, t, tx, rx; alignments)
            for j in axes(seg, 1), (ai, a) in enumerate(alignments)
                k = seg[j, ai]
                k in seen || (push!(seen, k); push!(search, QueueItem(k, :search, ri, t, pi, j, a, String[])))
            end
            fkey in seen || (push!(seen, fkey); push!(fields, QueueItem(fkey, :field, ri, t, pi, 0, -1, vec(seg))))
        end
        r.negrid || continue
        for ix in eachindex(negrid()[1])
            k = nekey(r, ix)
            k in seen || (push!(seen, k); push!(negrids, QueueItem(k, :negrid, ri, 0, ix, 0, -1, String[])))
        end
    end
    return [search; negrids; fields]
end

readresult(claims, key) = open(deserialize, joinpath(claims, key, "result.jls"))

function runsearch(item, runs, params)
    r = runs[item.run]
    tx, rx = r.paths[item.path]
    g = pathgeometry(tx, rx, r.background.pathstep)
    wvg = lock(PROFILE_LOCK) do
        waveguidesegment(g.mids[item.segment], g.wpts[item.segment].dist, r.background.dt, patchof(r), eeof(r);
                         elonly=r.background.elonly, scale=runscale(r, item.t), minflux=r.minflux)
    end
    me = LongwaveModePropagator.PhysicalModeEquation(tx.frequency, wvg)
    logger = TruthModes.WarnLogger()
    t0 = time()
    found = with_logger(logger) do
        TruthModes.searchsegment(me; regions=TruthModes.truthregions(; alignment=item.alignment), params)
    end
    return merge(found, (; seconds=time() - t0, warnings=logger.counts))
end

function runfield(item, runs, claims, params; alignments=(0, 1))
    r = runs[item.run]
    tx, rx = r.paths[item.path]
    seg, _, _ = pathkeys(r, item.t, tx, rx; alignments)
    found = [[readresult(claims, seg[j, a]) for j in axes(seg, 1)] for a in axes(seg, 2)]
    wvg = lock(PROFILE_LOCK) do
        segmentedwaveguide(tx, rx, r.background.dt, patchof(r), eeof(r); elonly=r.background.elonly,
                           pathstep=r.background.pathstep, scale=runscale(r, item.t), minflux=r.minflux)
    end
    t0 = time()
    amps, phases, _, warnings = fieldvariants(wvg, tx, rx, found; params)
    return (; amps, phases, warnings, seconds=time() - t0)
end

function runnegrid(item, runs)
    r = runs[item.run]
    _, y_grid, lola = negrid()
    ny = length(y_grid)
    scales, mf = nescales(r)
    t0 = time()
    ne = Array{Float64}(undef, ny, length(NE_Z), length(scales))
    for iy in 1:ny
        lon, lat = lola[(item.path - 1)*ny + iy]
        ne[iy, :, :] = lock(PROFILE_LOCK) do
            neprofiles(lon, lat, r.background.dt, patchof(r), eeof(r), scales, mf)
        end
    end
    return (; ne, seconds=time() - t0)
end

mutable struct QueueState
    const items::Vector{QueueItem}
    const claims::String
    const task::String
    const jobid::String
    const deadline::Float64
    const lock::ReentrantLock
    const done::Set{String}
    const failed::Set{String}
    cursor::Int
    longest::Float64
    measured::Bool
    lastclaim::Float64
    lastsweep::Float64
    lastscan::Float64
    nerunning::Int
end

isdone!(s::QueueState, k) = k in s.done || (isfile(joinpath(s.claims, k, "done")) && (push!(s.done, k); true))

function claim!(d, task, jobid)
    try
        mkdir(d)
    catch err
        err isa Base.IOError && return false
        rethrow()
    end
    write(joinpath(d, "task_" * task), jobid)
    return true
end

"Claim the next available item, or return `:wait`, `:finished` or `:stop` (time target)."
function nextitem!(s::QueueState)
    lock(s.lock) do
        time() + s.longest > s.deadline && return :stop
        time() - s.lastscan < 60 && return :wait
        n = length(s.items)
        pending = false
        for _ in 1:n
            i = s.cursor
            s.cursor = mod1(i + 1, n)
            item = s.items[i]
            k = item.key
            (k in s.failed || isdone!(s, k)) && continue
            d = joinpath(s.claims, k)
            isfile(joinpath(d, "failed")) && (push!(s.failed, k); continue)
            pending = true
            isdir(d) && continue
            item.kind === :negrid && s.nerunning > 0 && continue
            if item.kind === :field
                any(x -> x in s.failed || isfile(joinpath(s.claims, x, "failed")), item.deps) && (push!(s.failed, k); continue)
                all(x -> isdone!(s, x), item.deps) || continue
            end
            claim!(d, s.task, s.jobid) || continue
            item.kind === :negrid && (s.nerunning += 1)
            s.lastclaim = time()
            return item
        end
        s.lastscan = time()
        return pending ? :wait : :finished
    end
end

"Remove unfinished claims whose Slurm job is not running, at most every 10 minutes per process."
function sweep!(s::QueueState)
    lock(s.lock) do
        time() - s.lastsweep < 600 && return
        s.lastsweep = time()
        running = try
            Set(split(read(`squeue -h -u $(ENV["USER"]) -t R -o %i`, String)))
        catch
            return
        end
        isempty(running) && return   # this job is running, so an empty list means squeue failed
        for item in s.items
            k = item.key
            (k in s.done || k in s.failed) && continue
            d = joinpath(s.claims, k)
            isdir(d) || continue
            (isfile(joinpath(d, "done")) || isfile(joinpath(d, "failed"))) && continue
            owners = filter(startswith("task_"), readdir(d))
            isempty(owners) && continue
            strip(read(joinpath(d, first(owners)), String)) in running || rm(d; recursive=true, force=true)
        end
    end
end

function runitem!(s::QueueState, item, runs, params)
    d = joinpath(s.claims, item.key)
    t0 = time()
    try
        result = item.kind === :search ? runsearch(item, runs, params) :
                 item.kind === :field  ? runfield(item, runs, s.claims, params) :
                                         runnegrid(item, runs)
        mkpath(d)
        tmp = joinpath(d, "result.jls." * s.task)
        open(io -> serialize(io, result), tmp, "w")
        mv(tmp, joinpath(d, "result.jls"); force=true)
        touch(joinpath(d, "done"))
    catch err
        err isa InterruptException && rethrow()
        @error "Item failed" key=item.key exception=(err, catch_backtrace())
        try
            mkpath(d)
            write(joinpath(d, "failed"), sprint(showerror, err))
        catch
        end
    end
    elapsed = time() - t0
    lock(s.lock) do
        item.kind === :negrid && (s.nerunning -= 1)
        s.longest = s.measured ? max(s.longest, 1.25elapsed) : 1.25elapsed
        s.measured = true
    end
end

function consume!(s::QueueState, runs, params, idle_seconds)
    while true
        x = nextitem!(s)
        x isa QueueItem && (runitem!(s, x, runs, params); continue)
        x === :wait || return x
        time() - s.lastclaim > idle_seconds && return :idle
        sweep!(s)
        sleep(120)
    end
end

"""
    queueworker(runs, dir; task, jobid, target_hours, idle_minutes=20, item_hours=0.5, params=LMPParams())

Run queue items with every thread of this process until none is left, the next item would end
past `target_hours`, or none has become claimable for `idle_minutes`. Until one item has finished,
an item is assumed to take `item_hours`; afterwards 1.25 × the longest so far.
"""
function queueworker(runs, dir; task, jobid, target_hours, idle_minutes=20.0, item_hours=0.5,
                     params=LMPParams())
    TruthModes.checkdmodal()
    items = queueitems(runs)
    now = time()
    s = QueueState(items, mkpath(joinpath(dir, "claims")), task, jobid, now + 3600target_hours, ReentrantLock(),
                   Set{String}(), Set{String}(), 1, 3600item_hours, false, now, 0.0, 0.0, 0)
    @info "Truth queue worker" task jobid items=length(items) threads=Threads.nthreads() target_hours
    outcomes = fetch.([Threads.@spawn consume!(s, runs, params, 60idle_minutes) for _ in 1:Threads.nthreads()])
    @info "Truth queue worker finished" task outcomes
    return outcomes
end

"Counts of open, claimed, failed and done items, and a sample of done-item run times."
function queuestatus(runs, dir)
    items = queueitems(runs)
    claims = joinpath(dir, "claims")
    state(k) = isfile(joinpath(claims, k, "done")) ? :done : isfile(joinpath(claims, k, "failed")) ? :failed :
               isdir(joinpath(claims, k)) ? :claimed : :open
    for kind in (:search, :negrid, :field)
        ks = [it.key for it in items if it.kind === kind]
        st = state.(ks)
        @info "Truth queue" kind items=length(ks) done=count(==(:done), st) claimed=count(==(:claimed), st) failed=count(==(:failed), st) open=count(==(:open), st)
        dk = ks[st .== :done]
        isempty(dk) && continue
        secs = sort([readresult(claims, k).seconds for k in dk[unique(round.(Int, range(1, length(dk); length=min(200, length(dk)))))]])
        @info "Item seconds (sample)" kind n=length(secs) median=secs[cld(end, 2)] maximum=secs[end]
    end
end

"Write run `r`'s Ne grid, as `truth_Ne_grid` writes it, from its column results in `claims`."
function writenegrid(r::TruthRun, claims)
    x_grid, y_grid, lola = negrid()
    nx, ny = length(x_grid), length(y_grid)
    scales, _ = nescales(r)
    Ne_flat = Array{Float64}(undef, nx*ny, length(NE_Z), length(scales))
    for ix in 1:nx
        Ne_flat[(ix - 1)*ny .+ (1:ny), :, :] = readresult(claims, nekey(r, ix)).ne
    end
    Ne_grid = reshape(Ne_flat, ny, nx, length(NE_Z), length(scales))
    isnothing(r.ramp) && (Ne_grid = dropdims(Ne_grid; dims=4))
    jldsave(resdir(r.name * "_Ne_grid.jld2"); x_grid=collect(x_grid), y_grid=collect(y_grid),
            z_km=collect(NE_Z), Ne_grid, lola, scales)
end

"""
    assembletruth(runs, dir; alignments=(0, 1)) → incomplete

Write each run's modes files, observation file and (if requested) Ne grid, in the formats `truth`
and `truth_Ne_grid` write, from the results in `<dir>/claims`. Outputs with any item not done are
skipped and returned by name.
"""
function assembletruth(runs, dir; alignments=(0, 1))
    claims = joinpath(dir, "claims")
    isdone(k) = isfile(joinpath(claims, k, "done"))
    nc, nv = length(FIELDCOMPONENTS), length(alignments) + 1
    incomplete = String[]
    for r in runs
        if r.negrid
            nekeys = [nekey(r, ix) for ix in eachindex(negrid()[1])]
            nmissing = count(!isdone, nekeys)
            if nmissing > 0
                @warn "Ne grid incomplete, not written" r.name nmissing
                push!(incomplete, r.name * " (Ne grid)")
            else
                writenegrid(r, claims)
                @info "Ne grid written" r.name
            end
        end

        layout = [[pathkeys(r, t, tx, rx; alignments) for (tx, rx) in r.paths] for t in r.ts]
        allkeys = [k for L in layout for (seg, fkey, _) in L for k in [vec(seg); fkey]]
        nmissing = count(!isdone, allkeys)
        if nmissing > 0
            @warn "Run incomplete, not written" r.name nmissing failed=count(k -> isfile(joinpath(claims, k, "failed")), allkeys)
            push!(incomplete, r.name)
            continue
        end
        single = r.ts == [0]
        obsamp = Array{Float64}(undef, length(r.paths), nc, length(r.ts))
        obsphase = similar(obsamp)
        pert1 = nothing
        for (it, t) in enumerate(r.ts)
            L = layout[it]
            segs = [(i, j) for i in eachindex(r.paths) for j in axes(L[i][1], 1)]
            found = [[readresult(claims, L[i][1][j, a]) for (i, j) in segs] for a in eachindex(alignments)]
            for al in eachindex(alignments), k in eachindex(segs)
                w = found[al][k].warnings
                isempty(w) || @warn "Warnings during mode search" run=r.name t path=pathname(r.paths[segs[k][1]]) segment=segs[k][2] alignment=alignments[al] seconds=round(found[al][k].seconds; digits=1) counts=w
            end
            merged = [TruthModes.mergeroots([found[a][k] for a in eachindex(alignments)]) for k in eachindex(segs)]
            fields = [readresult(claims, L[i][2]) for i in eachindex(r.paths)]
            amps = Array{Float64}(undef, length(r.paths), nc, nv)
            phases = similar(amps)
            for i in eachindex(r.paths)
                amps[i, :, :] = fields[i].amps
                phases[i, :, :] = fields[i].phases
            end
            distances = [pathgeometry(r.paths[i]..., r.background.pathstep).wpts[j].dist for (i, j) in segs]
            pert = [L[i][3][j] != "bg" for (i, j) in segs]
            reused = it == 1 ? falses(length(segs)) : .!pert .& .!pert1
            it == 1 && (pert1 = pert)
            modesfile = resdir(r.name * (single ? "_modes.jld2" : "_modes_t$(t).jld2"))
            extra = single ? (;) : (; t, scale=runscale(r, t))
            a, p = savetruth(modesfile, r.paths, segs, distances, found, merged, amps, phases;
                seconds=[[found[al][k].seconds for k in eachindex(segs)] for al in eachindex(alignments)],
                warnings=[[found[al][k].warnings for k in eachindex(segs)] for al in eachindex(alignments)],
                fieldwarnings=[f.warnings for f in fields], reused, alignments, extra)
            obsamp[:, :, it] = a
            obsphase[:, :, it] = p
        end
        jldsave(resdir(r.name * ".jld2");
            obsamp=single ? obsamp[:, :, 1] : obsamp, obsphase=single ? obsphase[:, :, 1] : obsphase,
            components=collect(FIELDCOMPONENTS))
        @info "Truth run written" r.name
    end
    return incomplete
end