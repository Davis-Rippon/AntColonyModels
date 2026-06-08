export AntSystemState, ant_traversal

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

