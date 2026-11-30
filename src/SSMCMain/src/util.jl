################################################################################
# Handling arguments and similar bits
################################################################################
function smart_val(passed_val, default, target_size...)
    val = isnothing(passed_val) ? default : passed_val
    if isnothing(val)
        throw(ArgumentError("encountered a nothing argument which does not have a default"))
    end
    if !isa(val, AbstractArray)
        val = fill(val, target_size)
    end
    if size(val) != target_size
        throw(ArgumentError(@sprintf "could not correctly size passed argument, got %s and want %s" string(size(val)) string(target_size)))
    end
    val
end
smart_sval(pv, d, target_size...) = SArray{Tuple{target_size...}}(smart_val(pv, d, target_size...))
split_name_args(x) = x, ()
split_name_args(t::Tuple) = t[1], t[2:end]
export smart_val, smart_sval, split_name_args

################################################################################
# Miscelanious
################################################################################
function uninplace(f)
    function (u, args...)
        du = similar(u)
        f(du, u, args...)
        du
    end
end
export uninplace

"""
Jensen-Shannon divergence (log2, so in [0, 1]) of two abundance vectors, normalised first.
"""
function jsdiv(u, v)
    a = u ./ sum(u)
    b = v ./ sum(v)
    m = (a .+ b) ./ 2
    kl(x) = sum(xi == 0 ? 0.0 : xi * log2(xi / mi) for (xi, mi) in zip(x, m))
    (kl(a) + kl(b)) / 2
end
export jsdiv

################################################################################
# Various callbacks
################################################################################
mutable struct TimerCallback
    time_limit::Float64
    init_time::Float64
    last_time::Float64
    TimerCallback(limit) = new(limit, 0.0, 0.0)
end
function init_timer!(tc::TimerCallback)
    tc.init_time = time()
    tc.last_time = tc.init_time
end
function check_timer!(tc::TimerCallback)
    now = time()
    last_delta_t = now - tc.last_time
    if (now + last_delta_t - tc.init_time) > tc.time_limit
        true
    else
        tc.last_time = now
        false
    end
end
function make_timer_callback(limit)
    tc = TimerCallback(limit)
    DiscreteCallback(
        (u, t, i) -> check_timer!(tc),
        i -> terminate!(i, ReturnCode.MaxTime);
        initialize=(c, u, t, i) -> init_timer!(tc),
        save_positions=(false, false),
    )
end
export make_timer_callback

mutable struct ProgressCallback
    prog::Union{Nothing,Progress}
    dt::Float64
    next_t::Float64
    function ProgressCallback(T; t0=0.0)
        dt = (T - t0) / 1000
        new(nothing, dt, t0)
    end
end
function init_progress!(pc)
    pc.prog = Progress(1000)
end
function update_progress!(pc, t)
    if t > pc.next_t
        next!(pc.prog)
        pc.next_t += pc.dt
    end
    false
end
function finish_progress!(pc)
    finish!(pc.prog)
end
function make_progress_callback(T; t0=0.0)
    pc = ProgressCallback(T; t0)
    DiscreteCallback(
        (u, t, i) -> update_progress!(pc, t),
        i -> nothing;
        initialize=(c, u, t, i) -> init_progress!(pc),
        finalize=(c, u, t, i) -> finish_progress!(pc),
        save_positions=(false, false),
    )
end
export make_progress_callback

"""
Prints t, dt, step count and elapsed time every `every` seconds of wall clock.
Holds state, so make a fresh one per run.
"""
function make_walltime_progress_callback(label; every=60.0)
    t0 = time()
    nextat, nsteps = Ref(t0 + every), Ref(0)
    DiscreteCallback(
        function (u, t, _)
            nsteps[] += 1
            time() >= nextat[]
        end,
        function (i)
            @printf("[%s] t=%.3e  dt=%.3e  steps=%d  elapsed=%.0fs\n",
                label, i.t, i.dt, nsteps[], time() - t0)
            flush(stdout)
            nextat[] = time() + every
        end;
        save_positions=(false, false),
    )
end
export make_walltime_progress_callback

function make_ode_extinction_exit_callback(Ns, threshold=eps(); returncode=ReturnCode.Success)
    cond! = let Ns=Ns, threshold=threshold
        function(u, t, i)
            all(<(threshold), u[1:Ns])
        end
    end

    DiscreteCallback(cond!, (i) -> terminate!(i, returncode);
        # save_positions=(false, false),
    )
end
export make_ode_extinction_exit_callback

function make_extinction_threshold_callback(threshold)
    effect! = let threshold=threshold
        function(int)
            for i in eachindex(int.u)
                if int.u[i] < threshold
                    int.u[i] = 0.0
                end
            end
        end
    end

    DiscreteCallback((u, t, i) -> true, effect!;
        # save_positions=(false, false),
    )
end
export make_extinction_threshold_callback

function make_save_totbiom_callback(totbiom_vector, times_vector, Ns)
    effect! = let totbiom_vector=totbiom_vector, times_vector=times_vector, Ns=Ns
        function(int)
            push!(totbiom_vector, sum(@view int.u[1:Ns,:]) / size(int.u, 2))
            push!(times_vector, int.t)
        end
    end

    DiscreteCallback((u, t, i) -> true, effect!;
        save_positions=(false, false),
    )
end
export make_save_totbiom_callback

function make_stepped_saver_callback(sample_u, save_step=1)
    ts = Float64[]
    us = Vector{typeof(sample_u)}(undef, 0)

    effect! = let ts=ts, us=us, save_step=save_step, counter=1
        function(int)
            if mod(counter-1, save_step) == 0
                push!(ts, int.t)
                push!(us, copy(int.u))
            end
            counter += 1
        end
    end

    ts, us, DiscreteCallback((u, t, i) -> true, effect!;
        save_positions=(false, false),
    )
end
export make_stepped_saver_callback

################################################################################
# Plotting
################################################################################
struct FigureAxisAnything
    figure::Figure
    axis::Any
    obj::Any
end
show(io::IO, faa::FigureAxisAnything) = show(io, faa.figure)
show(io::IO, mime, faa::FigureAxisAnything) = show(io, mime, faa.figure)
export FigureAxisAnything

function make_grid(n;
    aspect_ratio=1.0, prioritize=:none,
    min_rows=1, max_rows=typemax(Int),
    min_cols=1, max_cols=typemax(Int)
)
    # Calculate initial number of columns based on aspect ratio
    cols = ceil(Int, sqrt(n * aspect_ratio))
    rows = ceil(Int, n / cols)

    # Adjust based on prioritization
    if prioritize == :rows
        rows = min(max(min_rows, rows), max_rows)
        cols = ceil(Int, n / rows)
    elseif prioritize == :cols
        cols = min(max(min_cols, cols), max_cols)
        rows = ceil(Int, n / cols)
    end

    # Ensure the grid fits within the specified limits
    rows = min(max(min_rows, rows), max_rows)
    cols = min(max(min_cols, cols), max_cols)

    return rows, cols
end
export make_grid

function log10ticks(es)
    (10.0 .^ es, [rich("10", superscript(string(e))) for e in es])
end
export log10ticks

function plot_binom_sample!(ax, xs, ns, num_repeats;
    proportions=false,
    sl_kwargs=(;),
    kwargs...
)
    if isa(num_repeats, Number)
        num_repeats = fill(num_repeats, length(ns))
    end

    xx = if proportions
        ns ./ num_repeats
    else
        ns
    end
    sl = scatterlines!(ax, xs, xx;
        kwargs..., sl_kwargs...,
    )

    mins = Float64[]
    maxs = Float64[]
    for (n, nrs) in zip(ns, num_repeats)
        bt = BinomialTest(n, nrs)
        ci = confint(bt; method=:wilson)
        if proportions
            push!(mins, ci[1])
            push!(maxs, ci[2])
        else
            push!(mins, ci[1] * nrs)
            push!(maxs, ci[2] * nrs)
        end
    end

    b = band!(ax, xs, mins, maxs;
        alpha=0.5,
        kwargs...
    )

    (sl, b)
end
function plot_binom_sample(xs, ns, num_repeats; figure=(;), axis=(;), kwargs...)
    fig = Figure(; figure...)
    ax = Axis(fig[1, 1]; axis...)
    xx = plot_binom_sample!(ax, xs, ns, num_repeats; kwargs...)
    FigureAxisAnything(fig, ax, xx)
end
export plot_binom_sample!, plot_binom_sample
