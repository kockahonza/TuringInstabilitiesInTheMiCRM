################################################################################
# Plots the final state of a spatial mmicrm model system
################################################################################
function plot_spatial_fs!(where, u, Ns, sN, dx, ss=nothing;
    axis=(;),
    scolor=i -> Cycled(i),
    rcolor=i -> Cycled(Ns + i),
)
    Nr = size(u)[1] - Ns
    xs = get_spatial_gridpoints_dx(sN, dx)

    gl = GridLayout(where)

    axs = Axis(gl[1, 1]; axis...)
    axr = Axis(gl[2, 1]; axis...)
    linkxaxes!(axs, axr)
    hidexdecorations!(axs)
    rowgap!(gl, 4.0)

    for i in 1:Ns
        lines!(axs, xs, u[i, :]; color=scolor(i))
    end
    for a in 1:Nr
        lines!(axr, xs, u[Ns+a, :]; color=rcolor(a))
    end

    if !isnothing(ss)
        for i in 1:Ns
            hlines!(axs, ss[i];
                color=scolor(i),
                linestyle=:dash
            )
        end
        for a in 1:Nr
            hlines!(axr, ss[Ns+a];
                color=rcolor(a),
                linestyle=:dash
            )
        end
    end

    axs, axr
end
function plot_spatial_fs(args...;
    figure=(;),
    kwargs...
)
    fig = Figure(; figure...)
    plot_spatial_fs!(fig[1, 1], args...; kwargs...)

    fig
end
export plot_spatial_fs!, plot_spatial_fs

################################################################################
# Space-time plots of 1D many strain solutions
################################################################################
"""
Cell edges for `heatmap` from cell centres. Interior edges at (geometric if
`geometric`) midpoints; outer edges at the outermost centres if `closed`, else
extrapolated half a cell out.
"""
function centres_to_edges(cs; closed=true, geometric=false)
    n = length(cs)
    if n < 2
        throw(ArgumentError("need at least 2 centres to define edges"))
    end
    mid(a, b) = geometric ? sqrt(a * b) : (a + b) / 2

    es = zeros(float(eltype(cs)), n + 1)
    for i in 1:(n-1)
        es[i+1] = mid(cs[i], cs[i+1])
    end
    if closed
        es[1] = cs[1]
        es[end] = cs[end]
    else
        es[1] = geometric ? cs[1]^2 / es[2] : 2 * cs[1] - es[2]
        es[end] = geometric ? cs[end]^2 / es[end-1] : 2 * cs[end] - es[end-1]
    end
    es
end
export centres_to_edges

"""
`n` indices into increasing positive `xs`, as evenly spaced in log as possible,
always keeping the first and last. `n=nothing` keeps everything.
"""
function log_spaced_indices(xs, n)
    N = length(xs)
    if isnothing(n) || (N <= n)
        return collect(1:N)
    end
    if n < 2
        throw(ArgumentError("cannot keep fewer than 2 points"))
    end

    ls = log.(xs)

    # the closest thing to evenly spaced in log space that the data allows
    is = Int[]
    for target in range(ls[1], ls[end], n)
        j = clamp(searchsortedfirst(ls, target), 1, N)
        if (j > 1) && ((ls[j] - target) > (target - ls[j-1]))
            j -= 1
        end
        push!(is, j)
    end
    unique!(is)

    # spend any leftover budget splitting the widest log gaps
    while length(is) < n
        besti, bestgap, bestj = 0, 0.0, 0
        for k in 1:(length(is)-1)
            a, b = is[k], is[k+1]
            b > a + 1 || continue # nothing left in between to add
            gap = ls[b] - ls[a]
            gap > bestgap || continue

            # whichever of the points in between sits closest to the middle
            mid = (ls[a] + ls[b]) / 2
            j = clamp(searchsortedfirst(ls, mid), a + 1, b - 1)
            if (j > a + 1) && ((ls[j] - mid) > (mid - ls[j-1]))
                j -= 1
            end

            besti, bestgap, bestj = k, gap, j
        end
        besti == 0 && break
        insert!(is, besti + 1, bestj)
    end

    is
end
export log_spaced_indices

# nb contiguous, as close to equal as possible, ranges covering 1:n
function even_blocks(n, nb)
    [(round(Int, (b - 1) * n / nb)+1):round(Int, b * n / nb) for b in 1:nb]
end

"""
    spacetime_data(ts, us, Ns, dx; kwargs...)
    spacetime_data(sol::ODESolution; kwargs...)

Space-time heatmap data for a 1D solution, `(; tedges, xedges, ts, strains)` with
`strains` an `Ns x nx x nt` array. Drops `t <= tmin`, then downsamples to at most
`max_nt` log-spaced times and `max_nx` block-averaged cells (`nothing` keeps all).
"""
function spacetime_data(ts, us, Ns, dx;
    tmin=nothing, max_nt=1500, max_nx=1000, quiet=false
)
    if length(ts) != length(us)
        throw(ArgumentError(@sprintf "got %d times but %d states" length(ts) length(us)))
    end
    if !issorted(ts)
        throw(ArgumentError("times must be increasing"))
    end

    # drop what cannot go on a log axis
    lo = isnothing(tmin) ? zero(eltype(ts)) : tmin
    keep = findall(>(lo), ts)
    if length(keep) < 2
        throw(ArgumentError(@sprintf "only %d of the times are greater than %g, need at least 2" length(keep) lo))
    end
    ts = ts[keep]
    us = us[keep]

    sN = size(us[1], 2)
    tis = log_spaced_indices(ts, max_nt)
    blocks = even_blocks(sN, isnothing(max_nx) ? sN : min(sN, max_nx))

    if !quiet && ((length(tis) < length(ts)) || (length(blocks) < sN))
        @info @sprintf "downsampled the space-time grid from %d x %d to %d x %d (space x time)" sN length(ts) length(blocks) length(tis)
    end

    strains = Array{float(eltype(us[1])),3}(undef, Ns, length(blocks), length(tis))
    for (ti, si) in enumerate(tis)
        u = us[si]
        for (xi, block) in enumerate(blocks)
            for i in 1:Ns
                strains[i, xi, ti] = mean(view(u, i, block))
            end
        end
    end

    (;
        tedges=centres_to_edges(ts[tis]; closed=true, geometric=true),
        xedges=[zero(dx); [last(block) * dx for block in blocks]],
        ts=ts[tis],
        strains
    )
end
function spacetime_data(sol::ODESolution; kwargs...)
    spacetime_data(spacetime_solargs(sol)...; kwargs...)
end
export spacetime_data

# (ts, us, Ns, dx) out of a 1D SMMiCRM solution
function spacetime_solargs(sol::ODESolution)
    params = sol.prob.p
    if !isa(params, AbstractSMMiCRMParams)
        throw(ArgumentError("this func can only plot solutions of SMMiCRM problems"))
    end
    if ndims(params) != 1
        throw(ArgumentError("this func can only plot 1D solutions of SMMiCRM problems"))
    end
    Ns, _ = get_Ns(params)
    (sol.t, sol.u, Ns, get_space(params).dx[1])
end

const SPACETIME_AXIS_DEFAULTS = (;
    yscale=log10,
    xlabel="Space",
    ylabel="Time",
    xgridvisible=false,
    ygridvisible=false,
)

"""
    plot_spacetime_biomass!(where, data; kwargs...)
    plot_spacetime_biomass!(where, ts, us, Ns, dx; tmin=nothing, max_nt=1500, max_nx=1000, kwargs...)
    plot_spacetime_biomass!(where, sol::ODESolution; kwargs...)
    plot_spacetime_biomass(args...; figure=(;), kwargs...)

Space-time heatmap of total biomass on a log time axis. `data` is from
`spacetime_data`. Returns `(; ax, hm, cb, data)`.
"""
function plot_spacetime_biomass!(where, data::NamedTuple;
    axis=(;),
    colormap=:viridis, colorscale=identity, colorrange=nothing,
    colorbar=false, colorbar_kwargs=(;)
)
    bs = dropdims(sum(data.strains; dims=1); dims=1)

    if isnothing(colorrange)
        pos = filter(>(0), vec(bs))
        hi = isempty(pos) ? 1.0 : maximum(pos)
        lo = if colorscale === identity
            0.0
        else
            isempty(pos) ? hi / 1e6 : minimum(pos)
        end
        colorrange = (lo, hi)
    end
    if !(colorrange[1] < colorrange[2]) # degenerate data, still needs a valid range
        colorrange = (colorrange[1], colorrange[1] + max(abs(colorrange[1]), 1.0))
    end
    if colorscale !== identity
        bs = clamp.(bs, colorrange...)
    end

    gl = GridLayout(where)
    ax = Axis(gl[1, 1]; merge(SPACETIME_AXIS_DEFAULTS, axis)...)
    hm = heatmap!(ax, data.xedges, data.tedges, bs; colormap, colorscale, colorrange)
    cb = if colorbar
        Colorbar(gl[1, 2], hm; merge((; label="Total biomass"), colorbar_kwargs)...)
    end

    (; ax, hm, cb, data)
end
function plot_spacetime_biomass!(where, ts, us, Ns, dx;
    tmin=nothing, max_nt=1500, max_nx=1000, quiet=false, kwargs...
)
    plot_spacetime_biomass!(where,
        spacetime_data(ts, us, Ns, dx; tmin, max_nt, max_nx, quiet); kwargs...)
end
function plot_spacetime_biomass!(where, sol::ODESolution; kwargs...)
    plot_spacetime_biomass!(where, spacetime_solargs(sol)...; kwargs...)
end
function plot_spacetime_biomass(args...; figure=(;), kwargs...)
    fig = Figure(; figure...)
    plot_spacetime_biomass!(fig[1, 1], args...; kwargs...)

    fig
end
export plot_spacetime_biomass!, plot_spacetime_biomass

_strain_color(strain_colors, i) = strain_colors[mod1(i, length(strain_colors))]
_strain_color(strain_colors::Function, i) = strain_colors(i)

function _blend_space(blend)
    if blend === :srgb
        RGB{Float64}
    elseif blend === :oklab
        Oklab{Float64}
    elseif blend === :lab
        Lab{Float64}
    else
        throw(ArgumentError(@sprintf "unknown blend space %s, should be one of :srgb, :oklab or :lab" string(blend)))
    end
end

_to_rgb(c) = mapc(x -> clamp(x, 0.0, 1.0), convert(RGB{Float64}, c))

function _lerp_color(a::C, b::C, t) where {C}
    C(comp1(a) + t * (comp1(b) - comp1(a)),
        comp2(a) + t * (comp2(b) - comp2(a)),
        comp3(a) + t * (comp3(b) - comp3(a)))
end

# componentwise weighted mean, in whatever space the colours are already given in
function _mix_in_space(xs, cols::AbstractVector{C}, q=1.0) where {C}
    tot = 0.0
    @inbounds for x in xs
        x > 0 && (tot += q == 1.0 ? x : x^q)
    end
    if !(tot > 0)
        return C(0.0, 0.0, 0.0)
    end

    c1 = c2 = c3 = 0.0
    @inbounds for i in eachindex(xs)
        x = xs[i]
        x > 0 || continue
        w = (q == 1.0 ? x : x^q) / tot
        c = cols[i]
        c1 += w * comp1(c)
        c2 += w * comp2(c)
        c3 += w * comp3(c)
    end

    C(c1, c2, c3)
end

"""
Colour of a community `xs`: strain colours averaged in `blend` space (`:srgb`,
`:oklab`, `:lab`), weighted by `xᵢ^q`. `q < 1` makes subdominant strains show more.
"""
function mix_composition_color(xs, strain_colors=ColorSchemes.tab20;
    blend=:srgb, q=1.0
)
    C = _blend_space(blend)
    cols = [convert(C, RGB{Float64}(_strain_color(strain_colors, i))) for i in eachindex(xs)]

    _to_rgb(_mix_in_space(xs, cols, q))
end
export mix_composition_color

"""
`nx x nt` colours from an `Ns x nx x nt` strains array: hue from
`mix_composition_color`, total biomass (normalised per `alphanorm`: `:global`,
`:time` or `:none`, then `alpha_transform`) shown as opacity (`biomass=:alpha`)
or as a blend from `background` (`biomass=:lightness`, opaque).
"""
function composition_colors(strains;
    blend=:srgb, biomass=:alpha, background=RGB{Float64}(1.0, 1.0, 1.0), q=1.0,
    alphanorm=:global, alpha_transform=identity, strain_colors=ColorSchemes.tab20
)
    if !(biomass in (:alpha, :lightness))
        throw(ArgumentError(@sprintf "unknown biomass channel %s, should be :alpha or :lightness" string(biomass)))
    end

    Ns, _, nt = size(strains)
    tots = dropdims(sum(strains; dims=1); dims=1)

    refs = if alphanorm === :global
        fill(maximum(tots), nt)
    elseif alphanorm === :time
        [maximum(view(tots, :, ti)) for ti in 1:nt]
    elseif alphanorm === :none
        ones(eltype(tots), nt)
    else
        throw(ArgumentError(@sprintf "unknown alphanorm %s, should be one of :global, :time or :none" string(alphanorm)))
    end

    C = _blend_space(blend)
    cols = [convert(C, RGB{Float64}(_strain_color(strain_colors, i))) for i in 1:Ns]

    _composition_colors(strains, tots, refs, cols, convert(C, RGB{Float64}(background)),
        q, biomass === :alpha, alpha_transform)
end
export composition_colors

# the pixel loop, behind a barrier so it specialises on the blend space
function _composition_colors(strains, tots, refs, cols::AbstractVector{C}, bg::C,
    q, usealpha, alpha_transform
) where {C}
    nx, nt = size(tots)
    empty = usealpha ? RGBA{Float64}(0.0, 0.0, 0.0, 0.0) : alphacolor(_to_rgb(bg), 1.0)

    out = Matrix{RGBA{Float64}}(undef, nx, nt)
    for ti in 1:nt
        ref = refs[ti]
        for xi in 1:nx
            b = tots[xi, ti]
            t = ((b > 0) && (ref > 0)) ? clamp(alpha_transform(b / ref), 0.0, 1.0) : 0.0
            if t == 0.0
                out[xi, ti] = empty
                continue
            end

            m = _mix_in_space(view(strains, :, xi, ti), cols, q)
            out[xi, ti] = if usealpha
                alphacolor(_to_rgb(m), t)
            else
                alphacolor(_to_rgb(_lerp_color(bg, m, t)), 1.0)
            end
        end
    end

    out
end

"""
    plot_spacetime_composition!(where, data; kwargs...)
    plot_spacetime_composition!(where, ts, us, Ns, dx; tmin=nothing, max_nt=1500, max_nx=1000, kwargs...)
    plot_spacetime_composition!(where, sol::ODESolution; kwargs...)
    plot_spacetime_composition(args...; figure=(;), kwargs...)

Space-time heatmap on a log time axis, colour = composition, intensity = biomass.
Kwargs other than `axis` go to `composition_colors`. Returns `(; ax, hm, data, colors)`.
"""
function plot_spacetime_composition!(where, data::NamedTuple; axis=(;), kwargs...)
    colors = composition_colors(data.strains; kwargs...)

    gl = GridLayout(where)
    ax = Axis(gl[1, 1]; merge(SPACETIME_AXIS_DEFAULTS, axis)...)
    hm = heatmap!(ax, data.xedges, data.tedges, colors)

    (; ax, hm, data, colors)
end
function plot_spacetime_composition!(where, ts, us, Ns, dx;
    tmin=nothing, max_nt=1500, max_nx=1000, quiet=false, kwargs...
)
    plot_spacetime_composition!(where,
        spacetime_data(ts, us, Ns, dx; tmin, max_nt, max_nx, quiet); kwargs...)
end
function plot_spacetime_composition!(where, sol::ODESolution; kwargs...)
    plot_spacetime_composition!(where, spacetime_solargs(sol)...; kwargs...)
end
function plot_spacetime_composition(args...; figure=(;), kwargs...)
    fig = Figure(; figure...)
    plot_spacetime_composition!(fig[1, 1], args...; kwargs...)

    fig
end
export plot_spacetime_composition!, plot_spacetime_composition
