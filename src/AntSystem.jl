using StatsBase
using Graphs
using DataStructures

export AntSystemState, ant_traversal, build_pheromone_graph, generate_candidate_paths, ant_system_optimisation

const AntTraversal = Tuple{Float64, Vector{Int}}

mutable struct AntSystemState # AS State
    const length::Int
    const α::Float64
    const β::Float64
    pheromones::Matrix{Float64}
    distances::Matrix{Float64}
end

mutable struct FastSet
    arr::Vector{Int}
    pos::Dict{Int, Int}
end

function FastSet(vals::Vector{Int})
    pos = Dict(v => i for (i, v) in enumerate(vals))
    return FastSet(copy(vals), pos)
end

function quick_delete!(fs::FastSet, value::Int)
    i = fs.pos[value]

    last = fs.arr[end]
    fs.arr[i] = last
    fs.pos[last] = i

    pop!(fs.arr)
    delete!(fs.pos, value)

    return true
end

function ant_traversal(as_state::AntSystemState, s::Int, visibility, debug_mode::Val = Val(false))::AntTraversal
    ph = as_state.pheromones
    ds = as_state.distances
    α = as_state.α
    β = as_state.β

    unvisited = collect(1:as_state.length) 
    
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
            w = ph[v, current_node] * visibility[v, current_node]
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

function ant_traversal_old(as_state::AntSystemState, s::Int, debug_mode::Val = Val(false))::AntTraversal
    ph = as_state.pheromones
    ds = as_state.distances
    α = as_state.α
    β = as_state.β

    unvisited = FastSet(collect(1:as_state.length))
    quick_delete!(unvisited, s)
    
    current_node::Int = s

    path = Vector{Int}()
    push!(path, current_node)

    total_dist = 0.0

    while !isempty(unvisited.arr)

        pheromones = @view ph[current_node, unvisited.arr]
        distances = @view ds[current_node, unvisited.arr]

        weights = similar(pheromones)

        @inbounds for i in eachindex(unvisited.arr)
            if distances[i] > 0
                dist = distances[i]
            else 
                dist = Inf
            end
            weights[i] = (pheromones[i]^α) * ((1.0/dist)^β)
        end

        next_node = sample(unvisited.arr, Weights(weights))

        total_dist += ds[current_node, next_node]
        quick_delete!(unvisited, next_node)

        push!(path, next_node)

        if (debug_mode === Val(true)) 
            println("Ant on $current_node, viewing $(unvisited.arr)")
            println("\tPHEROMONES: ", pheromones)
            println("\tDISTANCES: ", distances)
            println("\tWeights: ", weights)
            println("\t\tSelected: ", next_node)
        end

        current_node = next_node
    end

    total_dist += ds[current_node, s]
    push!(path, s)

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

function build_pheromone_graph(as_state::AntSystemState)
    return SimpleGraph(as_state.pheromones)
end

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
    pheromones = fill(initial_pheromone, num_nodes, num_nodes)
    as_state = AntSystemState(num_nodes, α, β, pheromones, distances)

    best_distance = Inf
    best_path = Vector{Int}()

    visibility = (1.0 ./ max.(distances, eps(Float64))) .^ β

    for _ in 1:iterations
        paths = generate_candidate_paths(as_state, num_ants - 1, visibility)

        current_best = minimum(paths)
        if current_best[1] < best_distance
            best_distance = current_best[1]
            best_path = current_best[2]
        end

        update_pheromones!(as_state, paths, ρ, Q)
    end

    return as_state.pheromones, (best_distance, best_path)
end
