using AntColonyModels
using CairoMakie 
using NetworkLayout
using GraphMakie
using Graphs, SimpleWeightedGraphs
using StatsBase
using Random

println("\n--- Fully Random Graph Test ---")

# ----------------------------
# Generate symmetric matrix safely
# ----------------------------
function random_symmetric_matrix(n, minv, maxv)
    A = rand(minv:maxv, n, n)
    A .= (A .+ A') ./ 2
    for i in 1:n
        A[i, i] = 0.0
    end
    return Float64.(A)
end

# ----------------------------
# Generate ACO instance
# ----------------------------
function random_aco_instance(n)
    pheromones = rand(0.5:0.1:2.0, n, n)
    pheromones .= (pheromones .+ pheromones') ./ 2
    for i in 1:n
        pheromones[i, i] = 0.0
    end

    distances = Float64.(rand(1:20, n, n))
    distances .= (distances .+ distances') ./ 2
    for i in 1:n
        distances[i, i] = 0.0
    end

    return pheromones, distances
end

# ----------------------------
# Random problem size
# ----------------------------
num_nodes = rand(8:16)
mock_pheromones, mock_distances = random_aco_instance(num_nodes)

# ACO parameters
α = 1.0
β = 2.0

# Create state
state = AntSystemState(num_nodes, α, β, mock_pheromones, mock_distances)

println("Nodes: ", num_nodes)

# ----------------------------
# Run multiple stochastic trials
# ----------------------------
println("\n--- Ant Traversal Runs ---")
s = sample(1:num_nodes)
result = @show ant_traversal(state, s, Val(false))

# ----------------------------
# Build and plot the pheromone graph with Makie + GraphMakie
# ----------------------------
graph = build_pheromone_graph(state)

# Extract edge weights from the SimpleWeightedGraph weight matrix.
# graph.weights is a sparse adjacency matrix of pheromone values.
# edge_weights = []
# Normalise weights to [1, 6] for edge line width
# w_min, w_max = extrema(edge_weights)
# norm_w =
#     w_min ≈ w_max ? fill(2.0, length(edge_weights)) :
#     1.0 .+ 5.0 .* (edge_weights .- w_min) ./ (w_max - w_min)

layout = SquareGrid(cols=12)
fig, ax, plt = graphplot(
    graph;
    layout=layout,
)

ax.title = "Pheromone Graph ($num_nodes nodes)"

save("pheromone_graph.png", fig)
println("Saved plot to pheromone_graph.png")
