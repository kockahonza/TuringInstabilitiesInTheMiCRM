module CustomSymlogScale
using Makie
using Printf

"""
Smooth symlog Makie scale, `y -> sign(y) * log10(1 + |y|/linthresh)`. Use with
`ticks`/`MinorTicks`, or just `kwargs`.
"""
function scale(linthresh)
    t = float(linthresh)
    t > 0. || throw(ArgumentError("linthresh must be positive"))
    forward = y -> sign(y) * log10(1. + abs(y) / t)
    inverse = z -> sign(z) * t * (exp10(abs(z)) - 1.)
    Makie.ReversibleScale(forward, inverse; limits=(-3f0, 3f0), name=:symlog10)
end

"""
    ticklabel(v)

`0` as itself, powers of 10 as `10^n`, anything else as a plain `%.3g` number.
"""
function ticklabel(v)
    v == 0. && return rich("0")
    sgn = v < 0. ? Makie.MINUS_SIGN : ""
    e = log10(abs(v))
    isapprox(e, round(e); atol=1e-9) || return rich(sgn * (@sprintf "%.3g" abs(v)))
    rich(sgn * "10", superscript(replace(string(round(Int, e)), "-" => Makie.MINUS_SIGN);
        offset=Vec2f(0.1, 0.)))
end

"""
Major ticks at exactly `vals`.
"""
ticks(vals::AbstractVector) = (vals, ticklabel.(vals))

"""
Ticks at 0 and ±10^n from `linthresh` up, at most `max_ticks`, dropping nonzero
ones with `|v| <= trim * linthresh`.
"""
function ticks(linthresh::Real; max_ticks=11, trim=0.)
    e0 = round(Int, log10(float(linthresh)))
    (vmin, vmax) -> begin
        hi = max(abs(vmin), abs(vmax))
        emax = max(hi > 0. ? floor(Int, log10(hi)) : e0, e0)
        estep = max(1, cld(2 * (emax - e0 + 1) + 1, max_ticks))
        vals = [0.]
        for e in e0:estep:emax
            push!(vals, 10.0^e, -10.0^e)
        end
        sort!(vals)
        filter!(v -> (vmin <= v <= vmax) && ((v == 0.) || (abs(v) > trim * linthresh)), vals)
        vals, ticklabel.(vals)
    end
end

"""
`n` minor ticks between each pair of major ticks, evenly spaced in data space.
"""
struct MinorTicks
    n::Int
end
MinorTicks() = MinorTicks(9)
function Makie.get_minor_tickvalues(mt::MinorTicks, _, tickvalues, vmin, vmax)
    vs = Float64[]
    for (lo, hi) in zip(tickvalues[1:(end-1)], tickvalues[2:end])
        append!(vs, range(lo, hi, mt.n + 2)[2:(end-1)])
    end
    filter!(v -> vmin <= v <= vmax, vs)
end

"""
Nearest decade to the smallest nonzero `|vals|`, but at least `floor_frac` times the largest.
"""
function guess_linthresh(vals...; floor_frac=1e-6)
    as = filter(>(0.), abs.(reduce(vcat, map(collect, vals))))
    isempty(as) && return 1.
    10.0^round(Int, log10(max(minimum(as), floor_frac * maximum(as))))
end

"""
All `Axis` kwargs for a symlog `dim` axis, eg `Axis(fig[1,1]; CustomSymlogScale.kwargs(1e-6)...)`.
"""
function kwargs(linthresh; dim=:y, max_ticks=11, trim=0., nminor=9, minorgrid=false)
    kws = (;
        scale=scale(linthresh),
        ticks=ticks(linthresh; max_ticks, trim),
        minorticks=MinorTicks(nminor),
        minorticksvisible=true,
        minorgridvisible=minorgrid,
    )
    NamedTuple(Symbol(dim, k) => v for (k, v) in pairs(kws)) # prefix each key with dim
end

end
export CustomSymlogScale
