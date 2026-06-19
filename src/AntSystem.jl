using StatsBase
using Graphs
using DataStructures

export AntSystemState, ant_traversal, build_pheromone_graph, generate_candidate_paths, ant_system_optimisation, ant_system_optimisation_and_visualisation, ant_system_optimisation_and_visualisation_simplified

const AntTraversal = Tuple{Float64, Vector{Int}}

mutable struct AntSystemState # AS State
    const length::Int
    const α::Float64
    const β::Float64
    pheromones::Matrix{Float64}
    distances::Matrix{Float64}
end

function ant_traversal(as_state::AntSystemState, s::Int, visibility, debug_mode::Val = Val(false))::AntTraversal
    ph = as_state.pheromones
    ds = as_state.distances
    α = as_state.α

    # This is "U" in the report, the list of nodes that the ant still has to visit
    unvisited = collect(1:as_state.length) 

    # remove start node
    unvisited[s] = unvisited[end]
    pop!(unvisited)

    current_node = s
    path = Vector{Int}(undef, as_state.length + 1)
    path[1] = current_node
    path_idx = 2

    total_dist = 0.0
    weights = Vector{Float64}(undef, as_state.length)

    while !isempty(unvisited)
        n_unvisited = length(unvisited)
        resize!(weights, n_unvisited)

        @inbounds for i in 1:n_unvisited
            v = unvisited[i]
            w = (ph[current_node, v]^α) * (visibility[current_node, v])
            weights[i] = isfinite(w) ? w : 0.0
        end

        if all(iszero, weights)
            weights .= 1.0
        end

        sampled_idx = sample(1:n_unvisited, Weights(weights))
        next_node = unvisited[sampled_idx]

        total_dist += ds[current_node, next_node]
        path[path_idx] = next_node
        path_idx += 1

        unvisited[sampled_idx] = unvisited[end]
        pop!(unvisited)

        current_node = next_node
    end

    total_dist += ds[current_node, s]
    path[end] = s

    return (total_dist, path)
end


function generate_candidate_paths(as_state::AntSystemState, n::Int, visibility)
    paths = Vector{AntTraversal}(undef, n + 1)

    for i in 0:n
        s = sample(1:as_state.length)
        path_len, path = ant_traversal(as_state, s, visibility)

        @inbounds paths[i + 1] = (path_len, path)
    end

    return paths
end

function update_pheromones!(as_state::AntSystemState, paths, ρ::Float64, Q::Float64)
    ph = as_state.pheromones

    @. ph *= (1.0 - ρ)

    for (dist, path) in paths
        contribution = Q / dist

        @inbounds for i in 1:(length(path) - 1)
            u = path[i] 
            v = path[i + 1]

            ph[u, v] += contribution
            ph[v, u] += contribution
        end
    end

    return nothing
end

# Main function for ACO
function ant_system_optimisation(
        distances::Matrix{Float64},
        α::Float64,
        β::Float64,
        ρ::Float64,
        Q::Float64,
        num_ants::Int,
        iterations::Int,
        initial_pheromone::Float64 = 1.0
    )
    num_nodes = size(distances, 1)
    # Initialise the pheromone matrix with uniform values
    pheromones = fill(initial_pheromone, num_nodes, num_nodes)
    as_state = AntSystemState(num_nodes, α, β, pheromones, distances)

    best_distance = Inf
    best_path = Vector{Int}()

    # This is the "dist" matrix transformed into the η (heuristic) values for all edges in the graph.
    # It is  pre-computed for efficiency
    visibility = (1.0 ./ max.(distances, eps(Float64))) .^ β

    # Every iteration 
    #   1. Generates ant paths using the current pheromone graph
    #   2. Updates Pheromones
    for _ in 1:iterations
        paths = generate_candidate_paths(as_state, num_ants, visibility)

        current_best = minimum(paths)
        if current_best[1] < best_distance
            best_distance = current_best[1]
            best_path = current_best[2]
        end

        update_pheromones!(as_state, paths, ρ, Q)
    end

    return as_state.pheromones, (best_distance, best_path)
end

# This struct is just meant to contain the runtime data of the algorithm so we 
# can generate visualisations of the pheromones, etc
struct AntSystemRuntimeData 
    best_distances::Vector{Tuple{Float64, Vector{Int}}}
    global_best_distances::Vector{Tuple{Int, Float64, Vector{Int}}}
    pheromone_record::Vector{Matrix}
    top_path_lengths::Vector{Vector{Float64}}  # one vector of top-N lengths per iteration

    AntSystemRuntimeData() = new(
                                Tuple{Float64, Vector{Int}}[],
                                Tuple{Int, Float64, Vector{Int}}[],
                                Matrix[],
                                Vector{Float64}[]
    )
end

function ant_system_optimisation_and_visualisation(
        distances::Matrix{Float64},
        α::Float64,
        β::Float64,
        ρ::Float64,
        Q::Float64,
        num_ants::Int,
        iterations::Int,
        initial_pheromone::Float64 = 1.0,
        pheromone_interval::Int = 1;
        top_n::Int = 5
    )
    num_nodes = size(distances, 1)
    pheromones = fill(initial_pheromone, num_nodes, num_nodes)
    as_state = AntSystemState(num_nodes, α, β, pheromones, distances)
 
    best_distance = Inf
    best_path = Vector{Int}()
 
    runtimeData = AntSystemRuntimeData()
    push!(runtimeData.pheromone_record, copy(pheromones))
 
    visibility = (1.0 ./ max.(distances, eps(Float64))) .^ β
 
    for i in 1:iterations
        paths = generate_candidate_paths(as_state, num_ants - 1, visibility)
 
        current_best = minimum(paths)
 
        if i % pheromone_interval == 0
            push!(runtimeData.pheromone_record, copy(as_state.pheromones))
        end
 
        push!(runtimeData.best_distances, (first(current_best), last(current_best)))
 
        if current_best[1] < best_distance
            push!(runtimeData.global_best_distances, (i, first(current_best), last(current_best)))
            best_distance = current_best[1]
            best_path = current_best[2]
        end
 
        # Record the top-N shortest path lengths found this iteration
        all_lengths = sort([first(p) for p in paths])
        n_take = min(top_n, length(all_lengths))
        push!(runtimeData.top_path_lengths, all_lengths[1:n_take])
 
        update_pheromones!(as_state, paths, ρ, Q)
    end
 
    return runtimeData, (best_distance, best_path)
end



# This only updates pheromone values from u -> v, not v -> u
function update_pheromones_directed!(as_state::AntSystemState, paths, ρ::Float64, Q::Float64)
    ph = as_state.pheromones
    @. ph *= (1.0 - ρ)

    for (dist, path) in paths
        contribution = Q / dist
        @inbounds for i in 1:(length(path) - 1)
            u = path[i]
            v = path[i + 1]
            ph[u, v] += contribution
        end
    end
end

# does it only from start=1 for monte carlo simulation
function generate_candidate_paths_simplified(as_state::AntSystemState, visibility)
    paths = Vector{AntTraversal}(undef, 1)

    s = 1
    path_len, path = ant_traversal(as_state, s, visibility)

    @inbounds paths[1] = (path_len, path)

    return paths
end

# This function is a modified version of the algorithm that 
# satisfies the markov-chain restrictions/assumptions 
function ant_system_optimisation_and_visualisation_simplified(
        distances::Matrix{Float64},
        α::Float64,
        β::Float64,
        ρ::Float64,
        Q::Float64,
        iterations::Int,
        initial_pheromone::Float64 = 1.0,
        pheromone_interval::Int = 1
    )
    num_nodes = size(distances, 1)
    pheromones = fill(initial_pheromone, num_nodes, num_nodes)
    as_state = AntSystemState(num_nodes, α, β, pheromones, distances)

    best_distance = Inf
    best_path = Vector{Int}()

    runtimeData = AntSystemRuntimeData()
    push!(runtimeData.pheromone_record, pheromones)

    visibility = (1.0 ./ max.(distances, eps(Float64))) .^ β

    for i in 1:iterations
        paths = generate_candidate_paths_simplified(as_state, visibility)

        current_best = minimum(paths)
        
        push!(runtimeData.best_distances, (first(current_best), last(current_best))) # Record the best_distance 

        if current_best[1] < best_distance
            push!(runtimeData.global_best_distances, (i, first(current_best), last(current_best))) # Record the global best_distance 
            best_distance = current_best[1]
            best_path = current_best[2]
        end

        update_pheromones_directed!(as_state, paths, ρ, Q)

        if i % pheromone_interval == 0
            push!(runtimeData.pheromone_record, copy(as_state.pheromones))
        end

    end

    return runtimeData, (best_distance, best_path)
end
