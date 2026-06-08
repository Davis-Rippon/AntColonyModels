using AntColonyModels
using Random, StatsBase

println("\n--- Flat Pheromone Randomness Test ---")

Random.seed!()  # intentionally NOT fixed for randomness

num_nodes = 4

# Nearly uniform pheromones → weak bias
mock_pheromones = [
    1.0  1.01 1.02 1.03;
    1.01 1.0  1.02 1.01;
    1.02 1.02 1.0  1.01;
    1.03 1.01 1.01 1.0
]

# Random-ish but symmetric distances
mock_distances = [
    0.0  5.0  9.0  4.0;
    5.0  0.0  3.0  8.0;
    9.0  3.0  0.0  2.0;
    4.0  8.0  2.0  0.0
]

α = 1.0
β = 2.0

state = AntSystemState(num_nodes, α, β, mock_pheromones, mock_distances)

println("\nRun 1:")
println(ant_traversal(state, 1, Val(false)))

println("\nRun 2:")
println(ant_traversal(state, 1, Val(false)))

println("\nRun 3:")
println(ant_traversal(state, 1, Val(false)))
