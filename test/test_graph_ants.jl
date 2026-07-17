using AntColonyModels
using Profile

using GLMakie 
using NetworkLayout
using GraphMakie
using Graphs, SimpleWeightedGraphs
using GeometryBasics
using Colors

function to_points(mat::AbstractMatrix{<:Real})
    n = size(mat, 1)
    pts = Vector{Point{2, Float64}}(undef, n)
    @inbounds for i in 1:n
        pts[i] = Point(mat[i, 1], mat[i, 2])
    end
    return pts
end

# Small test
distances_a280 = read_tsp("a280").weights
nodes_a280 = read_tsp("a280").nodes
pos = to_points(nodes_a280)

runtime_data_a280, best_path_a280 = @time ant_system_optimisation_and_visualisation( distances_a280,
    1.0,
    1.5,
    0.05,
    100.0,
    20,
    150,
    1.0,
    1 # Number of iterations before recording a pheromone
)

g = build_pheromone_graph(last(runtime_data_a280.pheromone_record))

weights = [g.weights[dst(e), src(e)] for e in edges(g)]

# normalize weights to [0, 1]
wmin, wmax = minimum(weights), maximum(weights)
norm_w = (weights .- wmin) ./ (wmax - wmin + 1e-9)

alphas = norm_w  

edge_colors = [RGBA(0.2, 0.2, 0.2, a) for a in alphas]

fig, ax, p = graphplot(g,
    layout = pos,
    nlabels = repr.(1:nv(g)),
    nlabels_fontsize = 10,
    node_marker = :circle,
    node_size = 12.0,
    edge_color = edge_colors   # <-- key change
)

ax.title = "Weighted Graph (Pheromone as Transparency)"
hidedecorations!(ax)
hidespines!(ax)

display(fig)

using GLMakie
using Colors
using GraphMakie

pheromone_history = runtime_data_a280.pheromone_record

g0 = build_pheromone_graph(first(pheromone_history))

# static parts
# nlabels = repr.(1:nv(g0))

# observables (these drive animation)
obs_colors = Observable([RGBA(0,0,0,1) for _ in edges(g0)])
obs_graph  = Observable(g0)

fig, ax, p = graphplot(
    obs_graph,
    layout = pos,
    # nlabels = nlabels,
    # nlabels_fontsize = 10,
    node_size = 5,
    edge_color = obs_colors;
    figure = (; size = (1200, 400))
)

ax.title = "ACO Pheromone Convergence"
hidedecorations!(ax)
hidespines!(ax)

display(fig)

# ----------------------------
# normalization helper
# ----------------------------
function pheromone_to_colors(g)
    w = [g.weights[dst(e), src(e)] for e in edges(g)]

    wmin, wmax = minimum(w), maximum(w)
    norm = (w .- wmin) ./ (wmax - wmin + 1e-9)

    return [RGBA(0.2, 0.2, 0.2, a) for a in norm]
end

# ----------------------------
# animation loop
# ----------------------------
framerate = 20

record(fig, "aco_pheromone.mp4", 1:length(pheromone_history); framerate=framerate) do i
    g = build_pheromone_graph(pheromone_history[i])

    obs_graph[] = g
    obs_colors[] = pheromone_to_colors(g)
end

# TODO add a part that shows the best path over the final pheromone


# g = build_pheromone_graph(first(runtime_data_a280.pheromone_record))
#
# weights = [g.weights[dst(e), src(e)] for e in edges(g)]
#
# # normalize weights to [0, 1]
# wmin, wmax = minimum(weights), maximum(weights)
# norm_w = (weights .- wmin) ./ (wmax - wmin + 1e-9)
#
# # map to alpha (invert if you want stronger pheromone = more visible)
# alphas = norm_w  # or 1 .- norm_w depending on preference
#
# edge_colors = [RGBA(0.2, 0.2, 0.2, a) for a in alphas]
#
# fig, ax, p = graphplot(g,
#     layout = pos,
#     nlabels = repr.(1:nv(g)),
#     nlabels_fontsize = 10,
#     node_marker = :circle,
#     node_size = 12.0,
#     edge_color = edge_colors   # <-- key change
# )
#
# ax.title = "Weighted Graph (Pheromone as Transparency)"
# hidedecorations!(ax)
# hidespines!(ax)
#
# display(fig)




# # p = plot_distances_overlay(runtime_data_a280)
# # display(p)
#
# graph = build_graph(last(runtime_data_a280.pheromone_record))
#
# layout = SquareGrid(cols=12)
# fig, ax, plt = graphplot(
#     graph;
#     layout=layout,
# )
#
# ax.title = "Pheromone Graph ($num_nodes nodes)"
#
# save("pheromone_graph.png", fig)
# println("Saved plot to pheromone_graph.png")
#
#
# fig, ax, plt = graphplot(
#                          graph;
#                          layout=Spring(iterations=2000),
#                         )
#
# fig, ax, plt = graphplot(
#                          graph;
#                          layout=Stress(iterations=2000),
#                         )
#
#

# graph = build_graph(distances_a280)
# fig, ax, plt = graphplot(
#                          graph;
#                          layout=pos
#                         )

