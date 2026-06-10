using StatsBase
using Graphs

export AntSystemState, ant_traversal, build_pheromone_graph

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

function ant_traversal(as_state::AntSystemState, s::Int, debug_mode::Val = Val(false))::Tuple{Float64, Vector{Int}}
    # Do one ant traversal over a graph, starting at "s".
    # return the distance as Float64 and the path as a vector of ints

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

    total_dist += ds[current_node, s] # return to the start again
    push!(path, s)

    return (total_dist, path)
end

function build_pheromone_graph(as_state::AntSystemState)
    return SimpleGraph(as_state.pheromones)
end
