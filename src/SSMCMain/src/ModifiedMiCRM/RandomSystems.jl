module RandomSystems

using Reexport
@reexport using ..ModifiedMiCRM

using StatsBase
using Distributions
using OhMyThreads
using HypothesisTests

function get_random_metabolic_process(prob_eating, cdist, ldist, num_byproducts, Nr)
    if rand() < prob_eating
        c = clamp(rand(cdist), 0.0, Inf)
        l = clamp(rand(ldist), 0.0, 1.0)
        byproducts = sample(1:Nr, num_byproducts; replace=false)
        bp_Ds = rand(length(byproducts))
        bp_Ds ./= sum(bp_Ds)
        D = fill(0.0, Nr)
        for (bp, bp_D) in zip(byproducts, bp_Ds)
            D[bp] = bp_D
        end

        c, l, D
    else
        0.0, 0.0, fill(0.0, Nr)
    end
end

struct RandomSystemSampler1
    Ns::Int # number of strains
    Nr::Int # number of resources

    m::Distribution
    r::Distribution

    num_influx_resources::Distribution
    K::Distribution

    prob_eating::Float64
    prob_eating_influx::Float64
    num_byproducts::Distribution

    c::Distribution
    l::Distribution
    cinflux::Distribution
    linflux::Distribution

    Ds::Distribution
    Dr::Distribution
    Drinflux::Distribution

    usenthreads::Union{Nothing,Int}
    function RandomSystemSampler1(Ns, Nr;
        m=1.0, r=1.0,
        num_influx_resources=1, K=1.0,
        prob_eating=1.0, prob_eating_influx=1.0, num_byproducts=0,
        c=1.0, l=0.5, cinflux=c, linflux=l,
        Ds=1e-12, Dr=1.0, Drinflux=Dr,
        usenthreads=nothing
    )
        if isa(m, Number)
            m = Dirac(m)
        elseif isa(m, Tuple) && length(m) == 2
            m = Normal(m[1], m[2])
        end
        if isa(r, Number)
            r = Dirac(r)
        elseif isa(r, Tuple) && length(r) == 2
            r = Normal(r[1], r[2])
        end
        if isa(num_influx_resources, Integer)
            num_influx_resources = Dirac(num_influx_resources)
        end
        if isa(K, Number)
            K = Dirac(K)
        elseif isa(K, Tuple) && length(K) == 2
            K = Normal(K[1], K[2])
        end
        if isa(num_byproducts, Integer)
            num_byproducts = Dirac(num_byproducts)
        end
        if isa(c, Number)
            c = Dirac(c)
        elseif isa(c, Tuple) && length(c) == 2
            c = Normal(c[1], c[2])
        end
        if isa(l, Number)
            l = Dirac(l)
        elseif isa(l, Tuple) && length(l) == 2
            l = Normal(l[1], l[2])
        end
        if isnothing(cinflux)
            cinflux = c
        elseif isa(cinflux, Number)
            cinflux = Dirac(cinflux)
        elseif isa(cinflux, Tuple) && length(cinflux) == 2
            cinflux = Normal(cinflux[1], cinflux[2])
        end
        if isnothing(linflux)
            linflux = l
        elseif isa(linflux, Number)
            linflux = Dirac(linflux)
        elseif isa(linflux, Tuple) && length(linflux) == 2
            linflux = Normal(linflux[1], linflux[2])
        end
        if isa(Ds, Number)
            Ds = Dirac(Ds)
        elseif isa(Ds, Tuple) && length(Ds) == 2
            Ds = Normal(Ds[1], Ds[2])
        end
        if isa(Dr, Number)
            Dr = Dirac(Dr)
        elseif isa(Dr, Tuple) && length(Dr) == 2
            Dr = Normal(Dr[1], Dr[2])
        end
        if isnothing(Drinflux)
            Drinflux = Dr
        elseif isa(Drinflux, Number)
            Drinflux = Dirac(Drinflux)
        elseif isa(Drinflux, Tuple) && length(Drinflux) == 2
            Drinflux = Normal(Drinflux[1], Drinflux[2])
        end

        new(Ns, Nr, m, r, num_influx_resources, K, prob_eating, prob_eating_influx, num_byproducts, c, l, cinflux, linflux, Ds, Dr, Drinflux, usenthreads)
    end
end
function (rsg::RandomSystemSampler1)()
    # as usual
    g = fill(1.0, rsg.Ns)
    w = fill(1.0, rsg.Nr)

    m = clamp.(rand(rsg.m, rsg.Ns), 0.0, Inf)
    r = clamp.(rand(rsg.r, rsg.Nr), 0.0, Inf)

    K = fill(0.0, rsg.Nr)
    num_influx_resources = rand(rsg.num_influx_resources)
    influx_resources = sample(1:rsg.Nr, num_influx_resources; replace=false)
    for a in influx_resources
        K[a] = clamp(rand(rsg.K), 0.0, Inf)
    end

    l = fill(0.0, (rsg.Ns, rsg.Nr))
    c = fill(0.0, (rsg.Ns, rsg.Nr))
    D = fill(0.0, (rsg.Ns, rsg.Nr, rsg.Nr))
    for a in 1:rsg.Nr
        isinflux = !iszero(K[a])
        for i in 1:rsg.Ns
            metabolic_process = if !isinflux
                get_random_metabolic_process(rsg.prob_eating, rsg.c, rsg.l, rand(rsg.num_byproducts), rsg.Nr)
            else
                get_random_metabolic_process(rsg.prob_eating_influx, rsg.cinflux, rsg.linflux, rand(rsg.num_byproducts), rsg.Nr)
            end
            c[i, a] = metabolic_process[1]
            l[i, a] = metabolic_process[2]
            D[i, :, a] .= metabolic_process[3]
        end
    end

    Ds = clamp.(rand(rsg.Ds, rsg.Ns), 0.0, Inf)
    Dr = clamp.(rand(rsg.Dr, rsg.Nr), 0.0, Inf)
    for a in influx_resources
        Dr[a] = clamp(rand(rsg.Drinflux), 0.0, Inf)
    end
    Ds = vcat(Ds, Dr)

    mmicrm_params = BMMiCRMParams(g, w, m, K, r, l, c, D, rsg.usenthreads)
    BSMMiCRMParams(mmicrm_params, Ds)
end
export RandomSystemSampler1

"""
Just like the above but the metabolic byproducts are fully determined by the uptaken resource
and not dependent on the strain which produced the byproducts. This mimics behaviour from
some previous articles.
"""
struct RandomSystemSampler1_noi
    Ns::Int # number of strains
    Nr::Int # number of resources

    m::Distribution
    r::Distribution

    num_influx_resources::Distribution
    K::Distribution

    prob_eating::Float64
    prob_eating_influx::Float64
    num_byproducts::Distribution

    c::Distribution
    l::Distribution
    cinflux::Distribution
    linflux::Distribution

    Ds::Distribution
    Dr::Distribution
    Drinflux::Distribution

    usenthreads::Union{Nothing,Int}
    function RandomSystemSampler1_noi(Ns, Nr;
        m=1.0, r=1.0,
        num_influx_resources=1, K=1.0,
        prob_eating=1.0, prob_eating_influx=1.0, num_byproducts=0,
        c=1.0, l=0.5, cinflux=c, linflux=l,
        Ds=1e-12, Dr=1.0, Drinflux=Dr,
        usenthreads=nothing
    )
        if isa(m, Number)
            m = Dirac(m)
        elseif isa(m, Tuple) && length(m) == 2
            m = Normal(m[1], m[2])
        end
        if isa(r, Number)
            r = Dirac(r)
        elseif isa(r, Tuple) && length(r) == 2
            r = Normal(r[1], r[2])
        end
        if isa(num_influx_resources, Integer)
            num_influx_resources = Dirac(num_influx_resources)
        end
        if isa(K, Number)
            K = Dirac(K)
        elseif isa(K, Tuple) && length(K) == 2
            K = Normal(K[1], K[2])
        end
        if isa(num_byproducts, Integer)
            num_byproducts = Dirac(num_byproducts)
        end
        if isa(c, Number)
            c = Dirac(c)
        elseif isa(c, Tuple) && length(c) == 2
            c = Normal(c[1], c[2])
        end
        if isa(l, Number)
            l = Dirac(l)
        elseif isa(l, Tuple) && length(l) == 2
            l = Normal(l[1], l[2])
        end
        if isnothing(cinflux)
            cinflux = c
        elseif isa(cinflux, Number)
            cinflux = Dirac(cinflux)
        elseif isa(cinflux, Tuple) && length(cinflux) == 2
            cinflux = Normal(cinflux[1], cinflux[2])
        end
        if isnothing(linflux)
            linflux = l
        elseif isa(linflux, Number)
            linflux = Dirac(linflux)
        elseif isa(linflux, Tuple) && length(linflux) == 2
            linflux = Normal(linflux[1], linflux[2])
        end
        if isa(Ds, Number)
            Ds = Dirac(Ds)
        elseif isa(Ds, Tuple) && length(Ds) == 2
            Ds = Normal(Ds[1], Ds[2])
        end
        if isa(Dr, Number)
            Dr = Dirac(Dr)
        elseif isa(Dr, Tuple) && length(Dr) == 2
            Dr = Normal(Dr[1], Dr[2])
        end
        if isnothing(Drinflux)
            Drinflux = Dr
        elseif isa(Drinflux, Number)
            Drinflux = Dirac(Drinflux)
        elseif isa(Drinflux, Tuple) && length(Drinflux) == 2
            Drinflux = Normal(Drinflux[1], Drinflux[2])
        end

        new(Ns, Nr, m, r, num_influx_resources, K, prob_eating, prob_eating_influx, num_byproducts, c, l, cinflux, linflux, Ds, Dr, Drinflux, usenthreads)
    end
end
function (rsg::RandomSystemSampler1_noi)()
    # as usual
    g = fill(1.0, rsg.Ns)
    w = fill(1.0, rsg.Nr)

    m = clamp.(rand(rsg.m, rsg.Ns), 0.0, Inf)
    r = clamp.(rand(rsg.r, rsg.Nr), 0.0, Inf)

    K = fill(0.0, rsg.Nr)
    num_influx_resources = rand(rsg.num_influx_resources)
    influx_resources = sample(1:rsg.Nr, num_influx_resources; replace=false)
    for a in influx_resources
        K[a] = clamp(rand(rsg.K), 0.0, Inf)
    end

    l = fill(0.0, (rsg.Ns, rsg.Nr))
    c = fill(0.0, (rsg.Ns, rsg.Nr))
    D = fill(0.0, (rsg.Ns, rsg.Nr, rsg.Nr))
    for a in 1:rsg.Nr
        isinflux = !iszero(K[a])

        # bit of a dummy, we just use this to generate the l value and D
        ldist = isinflux ? rsg.linflux : rsg.l
        _, l_res, D_res = get_random_metabolic_process(Inf, rsg.c, ldist, rand(rsg.num_byproducts), rsg.Nr)

        for i in 1:rsg.Ns
            cdist = isinflux ? rsg.cinflux : rsg.c
            prob_eating = isinflux ? rsg.prob_eating_influx : rsg.prob_eating
            if rand() < prob_eating
                c[i, a] = clamp(rand(cdist), 0.0, Inf)
                l[i, a] = l_res
                D[i, :, a] .= D_res
            else
                c[i, a] = 0.
                l[i, a] = 0.
                D[i, :, a] .= fill(0.0, rsg.Nr)
            end
        end
    end

    Ds = clamp.(rand(rsg.Ds, rsg.Ns), 0.0, Inf)
    Dr = clamp.(rand(rsg.Dr, rsg.Nr), 0.0, Inf)
    for a in influx_resources
        Dr[a] = clamp(rand(rsg.Drinflux), 0.0, Inf)
    end
    Ds = vcat(Ds, Dr)

    mmicrm_params = BMMiCRMParams(g, w, m, K, r, l, c, D, rsg.usenthreads)
    BSMMiCRMParams(mmicrm_params, Ds)
end
export RandomSystemSampler1_noi

# These are old names for the structs above, the aliases are kept for backwards compatibility
const JansSampler3 = RandomSystemSampler1
const JansSampler3_resdep_byproducts = RandomSystemSampler1_noi
export JansSampler3, JansSampler3_resdep_byproducts

end
