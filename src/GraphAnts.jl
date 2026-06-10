using Graphs, SimpleWeightedGraphs

export build_pheromone_graph, build_graph

function build_pheromone_graph(as_state::AntSystemState)
    return SimpleGraph(as_state.pheromones)
end

function build_pheromone_graph(pheromone_mat::Matrix{Float64})
    return SimpleWeightedGraph(pheromone_mat)
end

function build_graph(adj_mat::Matrix{Float64})
    return SimpleGraph(adj_mat)
end
