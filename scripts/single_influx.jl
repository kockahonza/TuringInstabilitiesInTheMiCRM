using SSMCMain, SSMCMain.ModifiedMiCRM
using SSMCMain.ModifiedMiCRM.RandomSystems

using Base.Threads, OhMyThreads
using ProgressMeter
using JLD2
using Geppetto
using DataFrames
using DataFramesMeta
using HypothesisTests

"""
SI random sampling scheme for paper
"""
function get_si_sampler_for_paper(K, li, DN=0.;
    N=20, M=N, B=3,
    DR=1.0,
    # Slightly random vars
    m=base10_lognormal(0.0, 0.001),
    c=base10_lognormal(0.0, 0.001),
    cinflux=base10_lognormal(0.0, 0.001),
    overrides=(;),
)
    RandomSystemSampler1(N, M;
        K,
        num_influx_resources=1,
        # strains
        m,
        # metabolisms - everything eats influx resource, no leakage on eating byproducts
        prob_eating=(B / M), prob_eating_influx=1.0,
        l=0.0, linflux=li,
        c, cinflux,
        # rest
        num_byproducts=Binomial(M, B / M), # applies to both!
        Ds=DN,
        Dr=DR,
        Drinflux=1.0,
        overrides...
    )
end
