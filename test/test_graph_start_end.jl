using AntColonyModels

using CairoMakie # Am using cairo for svg
using Plots
using NetworkLayout
using GraphMakie
using Graphs, SimpleWeightedGraphs
using GeometryBasics
using Colors
using GraphMakie

function to_points(mat::AbstractMatrix{<:Real})
    n = size(mat, 1)
    pts = Vector{Point{2, Float64}}(undef, n)
    @inbounds for i in 1:n
        pts[i] = Point(mat[i, 1], mat[i, 2])
    end
    return pts
end

distances_a280 = read_tsp("a280").weights
nodes_a280 = read_tsp("a280").nodes
pos = to_points(nodes_a280)

runtime_data_a280, best_path_a280 = @time ant_system_optimisation_and_visualisation( distances_a280,
    0.9,
    1.5,
    0.05,
    100.0,
    20,
    500,
    1.0,
    1 # Number of iterations before recording a pheromone
)

pheromone_history = runtime_data_a280.pheromone_record

g1 = build_pheromone_graph(pheromone_history[5])
g2 = build_pheromone_graph(last(pheromone_history))

function get_fig(g)
    weights = [g.weights[dst(e), src(e)] for e in edges(g)]

    wmin, wmax = minimum(weights), maximum(weights)
    norm_w = (weights .- wmin) ./ (wmax - wmin + 1e-9)

    alphas = norm_w  

    edge_colors = [RGBA(0, 0, 0, a) for a in alphas]

    fig, ax, p = graphplot(g,
        layout = pos,
        node_marker = :circle,
        node_size = 5.0,
        edge_color = edge_colors,
        edge_width = 1,
    )
    # ax.title = "Weighted Graph (Pheromone as Transparency)"
    hidedecorations!(ax)
    hidespines!(ax)

    return fig
end

fig1 = get_fig(g1)
save("iteration_5.png", fig1; px_per_unit = 6.0)

fig2 = get_fig(g2)
save("iteration_500.png", fig2; px_per_unit = 6.0)

