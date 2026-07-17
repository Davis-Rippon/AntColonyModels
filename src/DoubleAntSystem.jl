export double_ant_system_optimisation_and_visualisation

function double_ant_system_optimisation_and_visualisation(
        distances::Matrix{Float64},
        α1::Float64,
        β1::Float64,
        α2::Float64,
        β2::Float64,
        ρ::Float64,
        Q1::Float64,
        Q2::Float64,
        num_ants_1::Int,
        num_ants_2::Int,
        iterations::Int,
        initial_pheromone::Float64 = 1.0,
        pheromone_interval::Int = 1;
        top_n::Int = 5
    )
    num_nodes = size(distances, 1)
    pheromones = fill(initial_pheromone, num_nodes, num_nodes)
 
    as_state_1 = AntSystemState(num_nodes, α1, β1, pheromones, distances)
    as_state_2 = AntSystemState(num_nodes, α2, β2, pheromones, distances)
 
    best_distance = Inf
    best_path = Vector{Int}()
 
    runtimeData = AntSystemRuntimeData()
    push!(runtimeData.pheromone_record, copy(pheromones))
 
    visibility_1 = (1.0 ./ max.(distances, eps(Float64))) .^ β1
    visibility_2 = (1.0 ./ max.(distances, eps(Float64))) .^ β2
 
    for i in 1:iterations
        paths_1 = generate_candidate_paths(as_state_1, num_ants_1 - 1, visibility_1)
        paths_2 = generate_candidate_paths(as_state_2, num_ants_2 - 1, visibility_2)
 
        all_paths = vcat(paths_1, paths_2)
        current_best = minimum(all_paths)
 
        if i % pheromone_interval == 0
            push!(runtimeData.pheromone_record, copy(as_state_1.pheromones))
        end
 
        push!(runtimeData.best_distances, (first(current_best), last(current_best)))
 
        if current_best[1] < best_distance
            push!(runtimeData.global_best_distances, (i, first(current_best), last(current_best)))
            best_distance = current_best[1]
            best_path = current_best[2]
        end
 
        # Record the top-N shortest path lengths across BOTH populations this iteration
        all_lengths = sort([first(p) for p in all_paths])
        n_take = min(top_n, length(all_lengths))
        push!(runtimeData.top_path_lengths, all_lengths[1:n_take])
 
        update_pheromones!(as_state_1, paths_1, ρ, Q1)
        update_pheromones!(as_state_2, paths_2, 0.0, Q2)
    end
 
    return runtimeData, (best_distance, best_path)
end

