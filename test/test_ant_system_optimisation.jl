using AntColonyModels
using Profile

distances_a280 = read_tsp("a280").weights

pheromones, best_path = @time ant_system_optimisation(
    distances,
    1.0,
    5.0,
    0.1,
    1000.0,
    280,
    300,
    1.0
   )

distances_d1291 = read_tsp("d1291").weights

pheromones, best_path = @time ant_system_optimisation(
    distances,
    1.0,
    5.0,
    0.1,
    1000.0,
    280,
    300,
    1.0
   )

# @show pheromones
# @show best_path
