using AntColonyModels

tsp_a280 = read_tsp("a280")

tsp_a280.weights
tsp_a280.nodes

tsp_a280.optimal

as_state = AntSystemState(
                    tsp_a280.dimension,
                    1000,
                    9,
                    ones(size(tsp_a280.weights)),
                    tsp_a280.weights,
                   )



candidates = generate_candidate_paths(as_state, 200) # Generate 200 paths 

@show candidates
