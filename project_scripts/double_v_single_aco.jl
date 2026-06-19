using Printf
using Plots
using Plots.PlotMeasures
using AntColonyModels

# ==========================================
# Shared plotting defaults
# ==========================================
default(
    legend = :outerbottom,
    legend_columns = -1,
    legendfontsize = 12,
    guidefontsize = 16,
    tickfontsize = 13,
    titlefontsize = 18,
    linewidth = 2.5,
    framestyle = :box,
    size = (800, 600),
    margin = 4.5mm,
    dpi = 150,
)


# ==========================================
# Shared helper: plot top-N series as N lines over iterations
# ==========================================

function plot_top_n_series(
        top_lengths::Vector{Vector{Float64}};
        top_n::Int = 5,
        title::String = "Top $top_n path lengths per iteration",
        savepath::String = "top_n_paths.png"
    )
    iterations = length(top_lengths)

    # Group points by rank so each rank gets its own colour/legend entry
    colors = palette(:tab10, top_n)

    plt = plot(
        xlabel = "Iteration",
        ylabel = "Path length",
        title = title,
        legend = :outerbottom,
        legend_columns = 2,
    )

    for r in 1:top_n
        xs = Int[]
        ys = Float64[]
        for (i, lengths) in enumerate(top_lengths)
            if r <= length(lengths)
                push!(xs, i)
                push!(ys, lengths[r])
            end
        end

        scatter!(
            plt, xs, ys,
            label = "Rank $r",
            color = colors[r],
            markerstrokewidth = 0,
            markersize = 2,
        )
    end

    # Print the shortest 10 paths overall across the whole run
    all_lengths = sort(vcat(top_lengths...))
    n_print = min(10, length(all_lengths))
    println("\n--- Shortest $n_print path lengths overall: $title ---")
    for (rank, len) in enumerate(all_lengths[1:n_print])
        @printf("  %2d: %.4f\n", rank, len)
    end

    savefig(plt, savepath)
    return plt
end

# ==========================================
# Run single-population ACO and plot top-5 paths
# ==========================================
function run_and_plot_single(
        distances::Matrix{Float64};
        α::Float64 = 1.0,
        β::Float64 = 2.0,
        ρ::Float64 = 0.1,
        Q::Float64 = 100.0,
        num_ants::Int = 50,
        iterations::Int = 200,
        initial_pheromone::Float64 = 1.0,
        pheromone_interval::Int = 1,
        top_n::Int = 5,
        title::String = "Top $top_n path lengths per iteration (single-population ACO)",
        savepath::String = "top5_paths_single.png"
    )
    runtimeData, best = ant_system_optimisation_and_visualisation(
        distances, α, β, ρ, Q, num_ants, iterations,
        initial_pheromone, pheromone_interval;
        top_n = top_n
    )

    plt = plot_top_n_series(runtimeData.top_path_lengths; top_n, title, savepath)
    return runtimeData, best, plt
end


# ==========================================
# Run double-population ACO and plot top-5 paths
# ==========================================
function run_and_plot_double(
        distances::Matrix{Float64};
        α1::Float64 = 1.0,
        β1::Float64 = 5.0,
        α2::Float64 = 1.0,
        β2::Float64 = 0.5,
        ρ::Float64 = 0.1,
        Q1::Float64 = 100.0,
        Q2::Float64 = 100.0,
        num_ants_1::Int = 25,
        num_ants_2::Int = 25,
        iterations::Int = 200,
        initial_pheromone::Float64 = 1.0,
        pheromone_interval::Int = 1,
        top_n::Int = 5,
        title::String = "Top $top_n path lengths per iteration (Double ACO)",
        savepath::String = "top5_paths_double.png"
    )
    runtimeData, best = double_ant_system_optimisation_and_visualisation(
        distances,
        α1, β1, α2, β2,
        ρ, Q1, Q2,
        num_ants_1, num_ants_2,
        iterations,
        initial_pheromone,
        pheromone_interval;
        top_n = top_n
    )

    plt = plot_top_n_series(runtimeData.top_path_lengths; top_n, title, savepath)
    return runtimeData, best, plt
end


# ==========================================
# Generate the two report figures
# ==========================================
distances = read_tsp("a280").weights

run_and_plot_single(distances;
    iterations = 200,
    savepath = "top5_paths_single_a280.png",
    title = "Top 5 path lengths per iteration ACO (a280)")

run_and_plot_double(distances;
    iterations = 200,
    savepath = "top5_paths_double_a280.png",
    title = "Top 5 path lengths per iteration Double ACO (a280)")
