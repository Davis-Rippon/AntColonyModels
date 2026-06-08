export AntSystemState, ant_traversal

mutable struct AntSystemState # AS State
    const length::Int
    const α::Float64
    const β::Float64
    pheromones::Matrix{Float64}
    distances::Matrix{Float64}
end
