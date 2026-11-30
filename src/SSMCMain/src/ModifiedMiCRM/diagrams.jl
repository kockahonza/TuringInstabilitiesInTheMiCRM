"""
Use this one! sfss means semifull steady state - shows both strains and
resources and needs a steady state. This will show all strains which hold
at least strain_threshold worth of energy and all the resources that at least
one strain uses at a rate of at least edge_threshold. Everything shown is in
energies and their rates.
"""
function diagram_sfss_v3(p::AbstractMMiCRMParams, ss=nothing;
    strain_threshold=-Inf,
    colorscale=identity,
    node_colormap=colorschemes[:viridis],
    node_colorrange=nothing,
    node_colorscale=colorscale,
    edge_threshold=0.0,
    edge_colormap=colorschemes[:viridis],
    edge_colorrange=nothing,
    edge_colorscale=colorscale,
    cluster=false,
    maxedges=100,
)
    Ns, Nr = get_Ns(p)
    if isnothing(ss)
        ss = fill(1.0, Ns + Nr)
    end

    # prep graph
    g = digraph(rankdir="LR")
    node_names = vcat(["N" * string(i) for i in 1:Ns], ["R" * string(a) for a in 1:Nr])

    # make the C matrix first to decide on which resources to include
    C = Matrix{Float64}(undef, Nr, Ns)
    for i in 1:Ns
        for a in 1:Nr
            C[a, i] = ss[i] * p.c[i, a] * ss[Ns+a] * p.w[a]
        end
    end

    # find the nodes we care about
    strains_to_include = Int[]
    strain_E_vals = Float64[]
    resources_to_include = Int[]
    for i in 1:Ns
        val = ss[i] / p.g[i]
        if val > strain_threshold
            push!(strains_to_include, i)
            push!(strain_E_vals, val)
            # include resource that this strain uses
            for a in 1:Nr
                if !iszero(C[a, i]) && (C[a, i] > edge_threshold)
                    if !(a in resources_to_include)
                        push!(resources_to_include, a)
                    end
                end
            end
        end
    end
    if isempty(strains_to_include)
        return "No strains are above the threshold and so cannot build a diagram"
    end
    resource_E_vals = [ss[Ns+a] * p.w[a] for a in resources_to_include]

    strain_cvals = map(node_colorscale, strain_E_vals)
    resource_cvals = map(node_colorscale, resource_E_vals)
    if isnothing(node_colorrange)
        node_E_val_min, node_E_val_max = extrema(vcat(strain_cvals, resource_cvals))
        node_E_val_delta = node_E_val_max - node_E_val_min
    else
        node_E_val_min, node_E_val_max = node_colorrange
        node_E_val_delta = node_E_val_max - node_E_val_min
    end
    node_cfunc = if !iszero(node_E_val_delta)
        x -> (x - node_E_val_min) / node_E_val_delta
    else
        _ -> 1.0
    end

    # calculate edges/arrows we care about
    edges = []
    for i in strains_to_include
        for a in resources_to_include
            res_to_strain = C[a, i]
            if !iszero(res_to_strain) && (res_to_strain > edge_threshold)
                push!(edges, (
                    node_names[Ns+a], node_names[i], res_to_strain
                ))
            end
            strain_to_res = 0.0
            for b in 1:Nr
                strain_to_res += p.D[i, a, b] * p.l[i, b] * ss[i] * p.c[i, b] * ss[Ns+b] * p.w[b]
            end
            if !iszero(strain_to_res) && (strain_to_res > edge_threshold)
                push!(edges, (
                    node_names[i], node_names[Ns+a], strain_to_res
                ))
            end
        end
    end
    # add chemostat edges
    for a in resources_to_include
        val = p.K[a] * p.w[a]
        if !iszero(val) && (val > edge_threshold)
            push!(edges, (
                "chemostat", node_names[Ns+a], val
            ))
        end
    end

    if length(edges) > maxedges
        @error "Too many edges to draw, only drawing the first $maxedges"
        edges = edges[1:maxedges]
        return
    end

    edge_cvals = [edge_colorscale(v) for (_, _, v) in edges]
    if isnothing(edge_colorrange)
        edge_E_val_min, edge_E_val_max = extrema(edge_cvals; init=(0.0, 0.0))
        edge_E_val_delta = edge_E_val_max - edge_E_val_min
    else
        edge_E_val_min, edge_E_val_max = edge_colorrange
        edge_E_val_delta = edge_E_val_max - edge_E_val_min
    end
    edge_cfunc = if !iszero(edge_E_val_delta)
        x -> (x - edge_E_val_min) / edge_E_val_delta
    else
        _ -> 1.0
    end

    # draw the nodes
    g |> node("chemostat";
        label="chemostat",
        shape="rect"
        # color="#" * hex(get(node_colormap, 1.0))
    )
    if cluster
        influx_resource_cluster = subgraph(g, "cluster inR";
            label="Influx Resources",
        )
        strain_cluster = subgraph(g, "cluster N";
            label="Strains",
        )
        byproduct_resource_cluster = subgraph(g, "cluster byR";
            label="Byproduct Resources",
        )
    else
        influx_resource_cluster = g
        strain_cluster = g
        byproduct_resource_cluster = g
    end
    for (i, val, cval) in zip(strains_to_include, strain_E_vals, strain_cvals)
        label = @sprintf "N_%d\n%.3g" i val
        strain_cluster |> node(node_names[i];
            label,
            shape="ellipse",
            color="#" * hex(get(node_colormap, node_cfunc(cval)))
        )
    end
    for (a, val, cval) in zip(resources_to_include, resource_E_vals, resource_cvals)
        label = @sprintf "R_%d\n%.3g" a val
        target_cluster = if iszero(p.K[a])
            byproduct_resource_cluster
        else
            influx_resource_cluster
        end
        target_cluster |> node(node_names[Ns+a];
            label,
            shape="rect",
            color="#" * hex(get(node_colormap, node_cfunc(cval)))
        )
    end

    # draw the edges
    for ((out, in, val), cval) in zip(edges, edge_cvals)
        g |> edge(out, in;
            label=(@sprintf "%.3g" val),
            color="#" * hex(get(edge_colormap, edge_cfunc(cval)))
        )
    end

    g
end
export diagram_sfss_v3

"""
    diagram_image(g; dpi=150)

Render a graphviz diagram (eg from `diagram_sfss_v3`) to an image matrix that
Makie's `image!` shows the right way up, via a temp png.
"""
function diagram_image(g; dpi=150)
    f = tempname() * ".png"
    open(pipeline(`$(GraphvizDotLang.Graphviz_jll.dot()) -Tpng -Gdpi=$dpi -o $f`), "w", stdout) do io
        print(io, g)
    end
    img = Makie.FileIO.load(f)
    rm(f)
    rotr90(img)
end
export diagram_image
