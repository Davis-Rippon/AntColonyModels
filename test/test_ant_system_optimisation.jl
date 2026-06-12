using AntColonyModels
using Profile

using Plots
using GLMakie

#small test
distances_a280 = read_tsp("a280").weights

runtime_data_a280, best_path_a280 = @time ant_system_optimisation_and_visualisation(
    distances_a280,
    9.0,
    5.0,
    0.02,
    333.0,
    5,
    500,
   )

p = plot_distances_overlay(runtime_data_a280)
gui(p)

# # medium test
# distances_p654 = read_tsp("p654").weights
# runtime_data_p654, best_path_p654 = @time ant_system_optimisation_and_visualisation(
#     distances_p654,
#     1.0,
#     5.0,
#     0.1,
#     1000.0,
#     654,
#     300,
#     1.0
#    )
#
# p = plot_distances(runtime_data_p654)
# display(p)

# # Big test
# distances_d1291 = read_tsp("d1291").weights
#
# runtime_data_d1291, best_path_d1291 = @time ant_system_optimisation_and_visualisation(
#     distances_d1291,
#     1.0,
#     5.0,
#     0.1,
#     1000.0,
#     280,
#     3,
#     1.0
#    )
# p = plot_distances(runtime_data_d1291)
# display(p)
