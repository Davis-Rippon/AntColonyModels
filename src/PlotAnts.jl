using Plots

export plot_distances, plot_best_distances, plot_global_best_distances, plot_distances_overlay

function plot_best_distances(runtimeData)
        dists = [item[1] for item in runtimeData.best_distances]

        return plot(dists, 
             label = "Best Distance",
             xlabel = "Iteration",
             ylabel = "Distance",
             title = "Ant System Optimisation Progress",
             linewidth = 2,
             marker = :none # Optional: adds a dot at each iteration point
            )
end

function plot_global_best_distances(runtimeData)
    iters = [item[1] for item in runtimeData.global_best_distances]
    dists = [item[2] for item in runtimeData.global_best_distances]

    plot(
        iters,
        dists,
        label = "Global Best",
        xlabel = "Iteration",
        ylabel = "Distance",
        title = "Ant System: Global Best Progress",
        linewidth = 2,
        marker = :circle
    )
end

function plot_distances(runtimeData)
    p1 = plot_best_distances(runtimeData)
    p2 = plot_global_best_distances(runtimeData)

    return plot(
        p1,
        p2,
        layout = (2, 1),
        size = (800, 600),
        legend = true
    )
end

function plot_distances_overlay(runtimeData)
    best_dists = [item[1] for item in runtimeData.best_distances]
    global_iters = [item[1] for item in runtimeData.global_best_distances]
    global_dists = [item[2] for item in runtimeData.global_best_distances]
    push!(global_iters, first(size(best_dists))) # need additional global best to show last
    push!(global_dists, last(global_dists)) # in ACO it is only updated when it changes

    p = plot(
        best_dists,
        label = "Iteration Best",
        xlabel = "Iteration",
        ylabel = "Distance",
        title = "Ant System Optimisation Progress",
        linewidth = 0.5,
        marker = :none
    )

    plot!(
        p,
        global_iters,
        global_dists,
        label = "Global Best",
        color = :red,
        linewidth = 0.5,
        marker = :none
    )

    return p
end
