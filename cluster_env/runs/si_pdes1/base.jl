using Revise
using SSMCMain.ModifiedMiCRM, SSMCMain.ModifiedMiCRM.RandomSystems

include("../../../scripts/single_influx.jl")

using Base.Threads, OhMyThreads
using Printf
using ProgressMeter
using JLD2, Geppetto
using Random, Distributions
using DataFrames, DataFramesMeta
using LinearAlgebra


BLAS.set_num_threads(1)

################################################################################
# Cluster stage: generate SI systems and find their well-mixed steady states
################################################################################
function solve_si_odes(
    outfname, num_runs,
    K, l,
    T, tol;
    abstol=100 * tol,
    reltol=tol,
    N=20, M=20,
    si_u0=[fill(1., N); fill(0., M)],
    solver=TRBDF2,
    maxtime=30.,
    extinction_threshold=abstol,
    stagnation_floor=1e-8, # Inf disables
)
    rsg = get_si_sampler_for_paper(K, l; N, M) # the Ds it makes are dummies, dropped below
    N = rsg.Ns
    metadata = (;
        num_runs, K, l, T, abstol, reltol, N, M, si_u0, solver, maxtime,
        extinction_threshold, stagnation_floor,
        rsg,
    )

    params = Vector{BMMiCRMParams}(undef, num_runs)
    retcodes = Vector{ReturnCode.T}(undef, num_runs)
    final_states = Vector{Vector{Float64}}(undef, num_runs)
    final_Ts = Vector{Float64}(undef, num_runs)
    maxresids = Vector{Float64}(undef, num_runs)
    num_surv = Vector{Int}(undef, num_runs)
    hss_mrls = Vector{Float64}(undef, num_runs)

    prog = Progress(num_runs)
    @tasks for i in 1:num_runs
        @set scheduler = :greedy
        # @set ntasks = run_threads
        si_ps = rsg().mmicrm_params

        si_p = make_mmicrm_problem(si_ps, copy(si_u0), T)
        si_s = solve(si_p, solver();
            dense=false,
            save_everystep=false,
            callback=CallbackSet(make_timer_callback(maxtime), make_ode_extinction_exit_callback(N, extinction_threshold), PositiveDomain(copy(si_u0); save=false), make_stagnation_callback(si_ps, stagnation_floor)),
            abstol=abstol,
            reltol=reltol,
        )
        si_fs = si_s.u[end]

        params[i] = si_ps
        retcodes[i] = si_s.retcode
        final_states[i] = si_fs
        final_Ts[i] = si_s.t[end]
        maxresids[i] = mmicrmmaxresid(si_s)
        num_surv[i] = count(>(extinction_threshold), si_fs[1:N])
        hss_mrls[i] = maximum(real, eigvals!(make_M1(si_ps, si_fs)))

        next!(prog)
        flush(stdout)
    end
    finish!(prog)
    flush(stdout)

    df = DataFrame(; params, retcodes, final_states, final_Ts, maxresids, num_surv, hss_mrls)
    mark_good!(df)
    jldsave(outfname; metadata, df)
    df
end

function mark_good!(df; maxresid=1e-8, mrl=1e-12)
    df.good = map(eachrow(df)) do r
        (r.retcodes == ReturnCode.Success) && (r.maxresids < maxresid) &&
            (r.hss_mrls < mrl) && (r.num_surv > 0)
    end
    df
end

################################################################################
# Dispersion relations - the Ds only enter here
################################################################################
"""
    make_si_Ds(ps, DN, DI, DR)

Assemble the diffusion vector matching the state layout ([strains; resources]).
Strains get `DN`, the influx resources get `DI` and all remaining (byproduct)
resources get `DR`. The influx resources are the ones with a non-zero `K`.
"""
function make_si_Ds(ps, DN, DI, DR)
    Ns, Nr = get_Ns(ps)
    Ds = Vector{Float64}(undef, Ns + Nr)
    Ds[1:Ns] .= DN
    for a in 1:Nr
        Ds[Ns+a] = iszero(ps.K[a]) ? DR : DI
    end
    Ds
end

"""
    si_disprels(df, ks, DN, DI, DR; showprogress)

Dispersion relation of every row of a `solve_si_odes` dataframe, evaluated at
`ks`. Returns `(; Ds, mrls)`, the diffusion vector used for each system and its
max real eigenvalue at each k. Stick them on the df with
`df.Ds, df.mrls = si_disprels(df, ks, DN, DI, DR)`.
"""
function si_disprels(df, ks, DN, DI, DR;
    showprogress=true,
)
    Ds = Vector{Vector{Float64}}(undef, nrow(df))
    mrls = Vector{Vector{Float64}}(undef, nrow(df))
    prog = Progress(nrow(df); enabled=showprogress)
    @tasks for i in 1:nrow(df)
        Ds[i] = make_si_Ds(df.params[i], DN, DI, DR)
        mrls[i] = linstab_simple(df.params[i], Ds[i], df.final_states[i], ks)
        next!(prog)
        flush(stdout)
    end
    finish!(prog)
    flush(stdout)
    (; Ds, mrls)
end

################################################################################
# Peak wavenumbers and picking a system size
################################################################################
function disprel_peak_ks(df, ks, DN, DI, ps;
    showprogress=true,
)
    n = nrow(df)
    mrls = Matrix{Vector{Float64}}(undef, n, length(ps))
    peak_ks = Matrix{Union{Missing,Float64}}(undef, n, length(ps))
    peak_hs = Matrix{Union{Missing,Float64}}(undef, n, length(ps))
    at_edge = falses(n, length(ps))

    for (j, p) in enumerate(ps)
        mrls[:, j] = si_disprels(df, ks, DN, DI, p; showprogress).mrls
        for i in 1:n
            h, ki = findmax(mrls[i, j])
            if h <= 0.0
                peak_ks[i, j] = missing
                peak_hs[i, j] = missing
            else
                peak_ks[i, j] = ks[ki]
                peak_hs[i, j] = h
                at_edge[i, j] = (ki == 1) || (ki == length(ks))
            end
        end
    end

    (; mrls, peak_ks, peak_hs, at_edge)
end

num_peaks_in(L, k) = L * k / (2pi)

choose_L(k, num_peaks) = 2pi * num_peaks / k

function choose_Ls(peak_ks, min_peaks)
    Ls = Vector{Union{Missing,Float64}}(undef, size(peak_ks, 1))
    num_unstable = Vector{Int}(undef, size(peak_ks, 1))
    for i in axes(peak_ks, 1)
        pks = collect(skipmissing(peak_ks[i, :]))
        num_unstable[i] = length(pks)
        Ls[i] = isempty(pks) ? missing : choose_L(minimum(pks), min_peaks)
    end
    (; Ls, num_unstable)
end

################################################################################
# PDE solving
################################################################################
function run_si_pde(ps, Ds, u0, T, L;
    abstol=1e-7,
    reltol=1e-9,
    solver=QNDF,
    maxtime=60 * 60,
    solver_threads=nothing,
    save_step=500,
    extra_callbacks=(),
    kwargs...
)
    sN = size(u0, 2)
    dx = L / sN

    sps = BSMMiCRMParams(ps, Ds, CartesianSpace{1,Tuple{Periodic}}(SA[dx]), solver_threads)
    sp = make_smmicrm_problem(sps, copy(u0), T; jac_type=:sparse)

    if isnothing(save_step)
        saved_ts, saved_us, save_cbs = Float64[], typeof(u0)[], ()
    else
        saved_ts, saved_us, scb = make_stepped_saver_callback(u0, save_step)
        push!(saved_ts, 0.0)
        push!(saved_us, copy(u0))
        save_cbs = (scb,)
    end

    s = solve(sp, solver();
        dense=false,
        save_everystep=false,
        calck=false,
        abstol,
        reltol,
        callback=CallbackSet(make_timer_callback(maxtime), PositiveDomain(copy(u0); save=false),
            save_cbs..., extra_callbacks...),
        kwargs...
    )

    if !isnothing(save_step)
        push!(saved_ts, s.t[end])
        push!(saved_us, s.u[end])
    end

    (; s, saved_ts, saved_us)
end

function run_pde_setup(setup_fname, outdir;
    abstol=1e-7,
    reltol=1e-9,
    solver=QNDF,
    maxtime=60 * 60,
    rows=nothing,
    overwrite=false,
    run_threads=nthreads(),
    solver_threads=nothing,
    kwargs...
)
    setup = load(setup_fname)
    pde_df = setup["pde_df"]
    rows = isnothing(rows) ? (1:nrow(pde_df)) : rows
    mkpath(outdir)

    settings = (;
        setup_fname, abstol, reltol, solver, maxtime, run_threads, solver_threads,
        setup_metadata=setup["metadata"],
    )
    jldsave(joinpath(outdir, "settings.jld2"); settings)

    todo = [i for i in rows if overwrite || !isfile(joinpath(outdir, @sprintf("row%04d.jld2", i)))]
    @printf("%d/%d rows to run (%d already done), %d at a time with %s thread(s) each\n",
        length(todo), length(rows), length(rows) - length(todo),
        run_threads, isnothing(solver_threads) ? "1" : string(solver_threads))
    flush(stdout)

    prog = Progress(length(todo))
    @tasks for i in todo
        @set scheduler = :greedy
        @set ntasks = run_threads

        r = pde_df[i, :]
        try
            start_time = time()
            (; s, saved_ts, saved_us) = run_si_pde(r.params, r.Ds, r.u0, r.T, r.L;
                abstol, reltol, solver, maxtime, solver_threads, kwargs...
            )
            realtime = time() - start_time

            jldsave(joinpath(outdir, @sprintf("row%04d.jld2", i));
                pde_df_row=i,
                # main6 onwards names this column sys_i, earlier setups gdf_row;
                # both are the index of the system this row solves.
                gdf_row=hasproperty(r, :gdf_row) ? r.gdf_row : r.sys_i,
                df_row=r.df_row, p=r.p,
                L=r.L, sN=r.sN, T=r.T,
                retcode=s.retcode,
                final_state=s.u[end],
                final_T=s.t[end],
                maxresid=smmicrmmaxresid(s),
                num_saved=length(saved_ts),
                realtime,
                # the coarsening series, nearly all of the file. Separate keys
                # so collect_pde_runs can read the rest without pulling it in.
                saved_ts,
                saved_us,
                settings,
            )
            s = nothing
        catch e
            @printf("Row %d failed: %s\n", i, sprint(showerror, e))
        end
        GC.gc()

        next!(prog)
        flush(stdout)
    end
    finish!(prog)
    flush(stdout)

    outdir
end

function collect_pde_runs(outdir; states=false)
    cols = ["pde_df_row", "gdf_row", "df_row", "p", "L", "sN", "T",
        "retcode", "final_T", "maxresid", "num_saved", "realtime", "final_state"]
    states && append!(cols, ["saved_ts", "saved_us"])
    fnames = sort(filter(f -> startswith(f, "row") && endswith(f, ".jld2"), readdir(outdir)))
    df = DataFrame(map(fnames) do f
        jldopen(joinpath(outdir, f)) do d
            (; (Symbol(c) => d[c] for c in cols)...)
        end
    end)
    isempty(df) ? df : sort!(df, :pde_df_row)
end

function load_pde_states(outdir, i)
    jldopen(joinpath(outdir, @sprintf("row%04d.jld2", i))) do d
        (; ts=d["saved_ts"], us=d["saved_us"])
    end
end

################################################################################
# Main functions
################################################################################
function solve_many_si_odes()
    K = 10.
    l = 0.999
    T = 1e8
    tol = 1e-9
    @time df = solve_si_odes("ode_solves.jld2", 10000,
        K, l,
        T, tol,
    );
    @show count(df.good), nrow(df)
end

function make_pde_setup(ode_fname, out_fname,
    num_systems, ks, ps, DN, DI, num_peaks, sN;
    epsilon=1e-2,
    seed=1,
    extinction_threshold=1e-6,
)
    Random.seed!(seed)

    # Load ODE solves from before
    f = jldopen(ode_fname)
    fmd = f["metadata"]
    df = f["df"]
    close(f)
    (; K, l, T) = fmd
    @printf("ODE file: %d/%d good, K=%g l=%g T=%g\n", count(df.good), nrow(df), K, l, T)
    println("  good = Success && maxresid<1e-8 && hss mrl<1e-12 && num_surv>0 (mark_good! defaults)")

    # Remove extinct strains from PDE runs
    df = df[df.good, [:params, :final_states]]
    df.df_row = 1:nrow(df)
    for r in eachrow(df)
        xx = reduce_extinct(r.params, r.final_states, extinction_threshold)
        r.params = xx.params
        r.final_states = xx.final_state
    end
    Nss = first.(get_Ns.(df.params))
    maxresids = [mmicrmmaxresid(r.final_states, r.params) for r in eachrow(df)]
    @printf("after reduce_extinct: Ns in %s, maxresid in %s\n", extrema(Nss), extrema(maxresids))

    # Compute dispersion relations for all (system, p) combinations
    (; mrls, peak_ks, peak_hs, at_edge) = disprel_peak_ks(df, ks, DN, DI, ps)

    # Randomly pick systems that are unstable at all ps
    keep = findall([all(!ismissing, peak_ks[i, :]) for i in 1:nrow(df)])
    @printf("unstable at every p: %d/%d, peaks at the edge of ks: %d\n",
        length(keep), nrow(df), count(at_edge[keep, :]))
    keep = keep[sample(1:length(keep), num_systems; replace=false)]
    df = df[keep, :]
    mrls = mrls[keep, :]
    peak_ks = disallowmissing(peak_ks[keep, :])
    peak_hs = disallowmissing(peak_hs[keep, :])
    @printf("picked %d systems\n", nrow(df))

    # Choose L for each (system, p) combination
    Ls = choose_L.(peak_ks, num_peaks)
    dxs = Ls ./ sN
    for j in eachindex(ps)
        # unstable ks past Nyquist, pi/dx, are not resolved by the grid
        num_unres = count(i -> any(mrls[i, j][ks.>pi/dxs[i, j]] .> 0), 1:nrow(df))
        @printf("p=%g: peak k in %s, peak h in %s, L in %s, dx in %s, unstable past Nyquist %d\n",
            ps[j], extrema(peak_ks[:, j]), extrema(peak_hs[:, j]),
            extrema(Ls[:, j]), extrema(dxs[:, j]), num_unres)
    end

    # Prepare u0s with random perturbations
    u0s = map(1:nrow(df)) do i
        Ns, Nr = get_Ns(df.params[i])
        perturb_u0_uniform_prop(Ns, Nr, expand_u0_to_size((sN,), df.final_states[i]), epsilon)
    end

    # Prepare a dataframe with the setup
    sysjs = [(i, j) for i in 1:nrow(df) for j in eachindex(ps)]
    pde_df = DataFrame(;
        df_row=[df.df_row[i] for (i, _) in sysjs],
        sys_i=getindex.(sysjs, 1),
        p=[ps[j] for (_, j) in sysjs],
        params=[df.params[i] for (i, _) in sysjs],
        ode_params=[df.params[i] for (i, _) in sysjs],
        ode_hss=[df.final_states[i] for (i, _) in sysjs],
        Ds=[make_si_Ds(df.params[i], DN, DI, ps[j]) for (i, j) in sysjs],
        L=[Ls[i, j] for (i, j) in sysjs],
        sN=fill(sN, length(sysjs)),
        T=fill(T, length(sysjs)),
        u0=[u0s[i] for (i, _) in sysjs],
        mrls=[mrls[i, j] for (i, j) in sysjs],
    )

    metadata = (; K, l, ks, ps, DN, DI, num_peaks, sN, epsilon, seed)
    jldsave(out_fname; metadata, pde_df)
    @printf("wrote %d rows to %s, %.1f MB\n", nrow(pde_df), out_fname, filesize(out_fname) / 1e6)

    (; df, pde_df, metadata, mrls, peak_ks, peak_hs, Ls)
end
