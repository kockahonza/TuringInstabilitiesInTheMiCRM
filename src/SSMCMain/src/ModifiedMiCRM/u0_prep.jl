"""Converts a well-mixed state to a spatial one"""
function expand_u0_to_size(size::Tuple, nospaceu0)
    u0 = Array{eltype(nospaceu0),1 + length(size)}(undef, length(nospaceu0), size...)
    for ci in CartesianIndices(size)
        u0[:, ci] .= nospaceu0
    end
    u0
end
export expand_u0_to_size

################################################################################
# Adding spatial perturbations to a spatial u0
################################################################################
function perturb_u0_uniform(Ns, Nr, u0, e_s=nothing, e_r=nothing)
    N = Ns + Nr

    epsilon = if isnothing(e_r)
        smart_val(e_s, nothing, N)
    else
        vcat(smart_val(e_s, nothing, Ns), smart_val(e_r, nothing, Nr))
    end

    rand_pm_one = (2 .* rand(size(u0)...) .- 1)

    u0 .+ rand_pm_one .* epsilon
end
function perturb_u0_uniform_prop(Ns, Nr, u0, e_s=nothing, e_r=nothing)
    N = Ns + Nr

    epsilon = if isnothing(e_r)
        smart_val(e_s, nothing, N)
    else
        vcat(smart_val(e_s, nothing, Ns), smart_val(e_r, nothing, Nr))
    end

    rand_pm_one = (2 .* rand(size(u0)...) .- 1)

    u0 .* (1.0 .+ rand_pm_one .* epsilon)
end
export perturb_u0_uniform, perturb_u0_uniform_prop

################################################################################
# A more complex initial state, smooth but very varied, based on sines
################################################################################
function add_1d_many_sines!(u, numewaves, maxamp, dx;
    nmax=10
)
    sN = length(u)
    L = sN * dx
    xs = get_spatial_gridpoints_L(sN, L)

    for _ in 1:numewaves
        amp = rand() * maxamp
        origin = rand() * L
        n = rand(1:nmax)
        lambda = L / n
        xx = (2 * pi) / lambda
        u .+= amp .* sin.(xx .* (xs .- origin))
    end
end
export add_1d_many_sines!

function add_1d_many_sines2!(u, numewaves, maxamp;
    nmax=10 # this is in effect the maximum number of periods of a sine within the domain (should be at most sN / 10 or so)
)
    sN = length(u)
    xs = range(0.0, 1.0, sN)

    for _ in 1:numewaves
        amp = rand() * maxamp
        origin = rand()
        n = rand(1:nmax)
        xx = (2 * pi) * n
        u .+= amp .* sin.(xx .* (xs .- origin))
    end
end
export add_1d_many_sines2!

function get_siny_u0(N, M, sN, dx, Nbase, numwaves, extra_factor; kwargs...)
    NpM = N + M
    u0 = fill(0.0, NpM, sN)

    for i in 1:N
        N = @view u0[i, :]
        N .= Nbase
        add_1d_many_sines!(N, numwaves, extra_factor * Nbase / numwaves, dx; kwargs...)
    end

    clamp!(u0, 0.0, Inf)

    u0
end
export get_siny_u0
