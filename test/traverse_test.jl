using AntColonyModels

println("--- Setting up Test Data ---")

# Number of nodes (use Int, not Int32)
num_nodes = 3

# Pheromone matrix (τ)
mock_pheromones = [
    0.0  1.5  0.5;
    1.5  0.0  2.0;
    0.5  2.0  0.0
]

# Distance matrix (d)
mock_distances = [
     0.0  10.0  15.0;
    10.0   0.0  20.0;
    15.0  20.0   0.0
]

# Include ACO parameters α and β
α = 1.0
β = 2.0

# Instantiate state
state = AntSystemState(
    α,
    β,
    num_nodes,
    mock_pheromones,
    mock_distances,
)

println("\nRunning With Debug Mode Enabled\n")

# Run traversal starting from node 1
result = ant_traversal(state, 1, Val(true))

println("\n--- Result ---")
println(result)
