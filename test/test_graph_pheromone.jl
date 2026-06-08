using AntColonyModels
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
        A[i,i] = 0.0
    end
    return Float64.(A)
end

# ----------------------------
# Generate ACO instance
# ----------------------------
function random_aco_instance(n)

    # IMPORTANT: make Float64 upfront
    pheromones = rand(0.5:0.1:2.0, n, n)
    pheromones .= (pheromones .+ pheromones') ./ 2
    for i in 1:n
        pheromones[i,i] = 0.0
    end

    # FIX: ensure Float64 BEFORE symmetry averaging
    distances = Float64.(rand(1:20, n, n))

    distances .= (distances .+ distances') ./ 2

    for i in 1:n
        distances[i,i] = 0.0
    end

    return pheromones, distances
end
# ----------------------------
# Random problem size
# ----------------------------
num_nodes = rand(1:200)

mock_pheromones, mock_distances = random_aco_instance(num_nodes)

# ACO parameters
α = 1.0
β = 2.0

# Create state
state = AntSystemState(num_nodes, α, β, mock_pheromones, mock_distances)

# Print instance
println("Nodes: ", num_nodes)
# println("\nPheromones:\n", mock_pheromones)
# println("\nDistances:\n", mock_distances)

# ----------------------------
# Run multiple stochastic trials
# ----------------------------
println("\n--- Ant Traversal Runs ---")

for i in 1:5
    s = sample(1:num_nodes)
    println("Run $i (s: $s):")
    println(ant_traversal(state, s, Val(false)))
end
