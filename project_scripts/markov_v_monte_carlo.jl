using LinearAlgebra
using Printf
using Plots
using AntColonyModels
using Plots.PlotMeasures

struct HistoryState
    sequence::Vector{String}
    tau_opt::Float64
    tau_trap::Float64
    iteration::Int
end

# ==========================================
# Markov Chain Analysis
# ==========================================
function markov_chain_absorption(
        alpha::Float64,
        beta::Float64,
        rho::Float64,
        q_val::Float64,
        l_opt::Float64,
        l_trap::Float64,
        d_a_b::Float64,
        d_a_c::Float64,
        n_horizon::Int,
        threshold_opt::Float64,
        threshold_trap::Float64;
        verbose::Bool = true
    )::Tuple{Float64, Float64, Float64}

    eta_opt  = 1.0 / d_a_b
    eta_trap = 1.0 / d_a_c

    A1_IDX, A2_IDX, A3_IDX = 1, 2, 3

    queue             = [HistoryState(String[], 1.0, 1.0, 0)]
    transient_states  = HistoryState[]
    transitions       = Dict{Int, Dict{Int, Float64}}()
    state_counter     = 3
    state_to_idx      = Dict{Vector{String}, Int}()

    if verbose
        println("--- Traversing State Tree ---")
    end

    while !isempty(queue)
        current = popfirst!(queue)

        ratio    = current.tau_opt / (current.tau_opt + current.tau_trap)
        seq_name = isempty(current.sequence) ? "∅" : join(current.sequence, "->")

        state_counter += 1
        current_idx = state_counter
        state_to_idx[current.sequence] = current_idx
        push!(transient_states, current)
        transitions[current_idx] = Dict{Int, Float64}()

        if verbose
            @printf("State [%s]: Iteration %d | ratio = %.3f\n", seq_name, current.iteration, ratio)
        end

        num_opt  = (current.tau_opt^alpha)  * (eta_opt^beta)
        num_trap = (current.tau_trap^alpha) * (eta_trap^beta)
        p_opt    = num_opt / (num_opt + num_trap)

        seq_opt         = vcat(current.sequence, ["Opt"])
        tau_opt_if_opt  = (1 - rho) * current.tau_opt  + (q_val / l_opt)
        tau_trap_if_opt = (1 - rho) * current.tau_trap

        seq_trap          = vcat(current.sequence, ["Trap"])
        tau_opt_if_trap   = (1 - rho) * current.tau_opt
        tau_trap_if_trap  = (1 - rho) * current.tau_trap + (q_val / l_trap)

        if current.iteration + 1 == n_horizon
            ratio_if_opt = tau_opt_if_opt / (tau_opt_if_opt + tau_trap_if_opt)
            if ratio_if_opt >= threshold_opt
                transitions[current_idx][A1_IDX] = get(transitions[current_idx], A1_IDX, 0.0) + p_opt
            elseif ratio_if_opt <= threshold_trap
                transitions[current_idx][A2_IDX] = get(transitions[current_idx], A2_IDX, 0.0) + p_opt
            else
                transitions[current_idx][A3_IDX] = get(transitions[current_idx], A3_IDX, 0.0) + p_opt
            end
        else
            push!(queue, HistoryState(seq_opt, tau_opt_if_opt, tau_trap_if_opt, current.iteration + 1))
        end

        if current.iteration + 1 == n_horizon
            ratio_if_trap = tau_opt_if_trap / (tau_opt_if_trap + tau_trap_if_trap)
            if ratio_if_trap <= threshold_trap
                transitions[current_idx][A2_IDX] = get(transitions[current_idx], A2_IDX, 0.0) + (1.0 - p_opt)
            elseif ratio_if_trap >= threshold_opt
                transitions[current_idx][A1_IDX] = get(transitions[current_idx], A1_IDX, 0.0) + (1.0 - p_opt)
            else
                transitions[current_idx][A3_IDX] = get(transitions[current_idx], A3_IDX, 0.0) + (1.0 - p_opt)
            end
        else
            push!(queue, HistoryState(seq_trap, tau_opt_if_trap, tau_trap_if_trap, current.iteration + 1))
        end
    end

    num_transient = length(transient_states)
    if verbose
        println("\nTotal Transient States: ", num_transient)
    end

    Q_mat = zeros(Float64, num_transient, num_transient)
    R_mat = zeros(Float64, num_transient, 3)

    for (i, state) in enumerate(transient_states)
        idx = state_to_idx[state.sequence]

        num_opt  = (state.tau_opt^alpha)  * (eta_opt^beta)
        num_trap = (state.tau_trap^alpha) * (eta_trap^beta)
        p_opt    = num_opt / (num_opt + num_trap)

        seq_opt = vcat(state.sequence, ["Opt"])
        if haskey(state_to_idx, seq_opt)
            j = findfirst(x -> x.sequence == seq_opt, transient_states)
            Q_mat[i, j] = p_opt
        end

        seq_trap = vcat(state.sequence, ["Trap"])
        if haskey(state_to_idx, seq_trap)
            j = findfirst(x -> x.sequence == seq_trap, transient_states)
            Q_mat[i, j] = 1.0 - p_opt
        end

        trans_dict = transitions[idx]
        R_mat[i, 1] = get(trans_dict, A1_IDX, 0.0)
        R_mat[i, 2] = get(trans_dict, A2_IDX, 0.0)
        R_mat[i, 3] = get(trans_dict, A3_IDX, 0.0)
    end

    if verbose
        println("\n--- Q Matrix (Transient to Transient) ---")
        display(round.(Q_mat, digits=4))
        println("\n--- R Matrix (Transient to Absorbing [A1, A2, A3]) ---")
        display(round.(R_mat, digits=4))
    end

    I_mat = Matrix{Float64}(I, num_transient, num_transient)
    B     = inv(I_mat - Q_mat) * R_mat

    if verbose
        println("\n--- Absorption Probabilities (From Root Node) ---")
        @printf("Probability of Success (A1):    %.4f\n", B[1, 1])
        @printf("Probability of Stagnation (A2): %.4f\n", B[1, 2])
        @printf("Probability of Deadlock (A3):   %.4f\n", B[1, 3])
    end

    return (B[1, 1], B[1, 2], B[1, 3])
end


# ==========================================
# Monte Carlo Simulation
# ==========================================
function monte_carlo_absorption(
        alpha::Float64,
        beta::Float64,
        rho::Float64,
        q_val::Float64,
        num_iterations::Int,
        threshold_opt::Float64,
        threshold_trap::Float64,
        num_trials::Int,
        d_a_b::Float64,
        d_a_c::Float64;
        verbose::Bool = true
    )::Tuple{Float64, Float64, Float64}

    # Deceptive graph — constant structure
    # Optimal: 1→2→3→4→1 = d_a_b + (13 - d_a_b) + 13.5 + 13.5 = 40.0
    # Trap:    1→4→3→2→1 = d_a_c + (46 - d_a_c) + 44.0 + 10.0 = 100.0
    distances = fill(Inf, 4, 4)
    for i in 1:4 distances[i, i] = 0.0 end
    distances[1, 2] = d_a_b
    distances[2, 3] = 10.0 + 3 - d_a_b
    distances[3, 4] = 13.5
    distances[4, 1] = 13.5
    distances[1, 4] = d_a_c
    distances[4, 3] = 44.0 + 2 - d_a_c
    distances[3, 2] = 44.0
    distances[2, 1] = 10.0

    success_count    = 0
    stagnation_count = 0
    deadlock_count   = 0

    if verbose
        println("Running $num_trials Monte Carlo simulations...")
    end

    for _ in 1:num_trials
        runtime_data, _ = ant_system_optimisation_and_visualisation_simplified(
            distances,
            alpha,
            beta,
            rho,
            q_val,
            num_iterations,
            1.0,
            1
        )

        final_pheromones = runtime_data.pheromone_record[end]
        tau_opt          = final_pheromones[1, 2]
        tau_trap         = final_pheromones[1, 4]
        ratio            = tau_opt / (tau_opt + tau_trap)

        if ratio >= threshold_opt
            success_count += 1
        elseif ratio <= threshold_trap
            stagnation_count += 1
        else
            deadlock_count += 1
        end
    end

    p_success    = success_count    / num_trials
    p_stagnation = stagnation_count / num_trials
    p_deadlock   = deadlock_count   / num_trials

    if verbose
        println("\n--- Monte Carlo Empirical Probabilities ---")
        @printf("Probability of Success (A1):    %.4f\n", p_success)
        @printf("Probability of Stagnation (A2): %.4f\n", p_stagnation)
        @printf("Probability of Deadlock (A3):   %.4f\n", p_deadlock)
    end

    return (p_success, p_stagnation, p_deadlock)
end


# ==========================================
# Shared plotting defaults
# ==========================================
default(
    legend = :outerbottom,
    legend_columns=-1,
    legendfontsize = 12,
    guidefontsize = 16,
    tickfontsize = 13,
    titlefontsize = 18,
    linewidth = 2.5,
    framestyle = :box,
    size = (800, 600),
    margin=4.5mm,
    dpi = 150,
)


# ==========================================
# Figure 1: Effect of beta on absorption probabilities
# ==========================================
function plot_beta_change(;
        alpha::Float64 = 1.0,
        rho::Float64 = 0.1,
        q_val::Float64 = 100.0,
        l_opt::Float64 = 40.0,
        l_trap::Float64 = 100.0,
        d_a_b::Float64 = 5.0,
        d_a_c::Float64 = 2.0,
        n_horizon::Int = 5,
        threshold_opt::Float64 = 0.80,
        threshold_trap::Float64 = 0.20,
        beta_range = range(0.0, 1.0, length = 41),
        savepath::String = "results/beta_change.png"
    )

    success    = Float64[]
    stagnation = Float64[]
    deadlock   = Float64[]

    for beta in beta_range
        a1, a2, a3 = markov_chain_absorption(
            alpha, beta, rho, q_val, l_opt, l_trap,
            d_a_b, d_a_c, n_horizon, threshold_opt, threshold_trap;
            verbose = false
        )
        push!(success, a1)
        push!(stagnation, a2)
        push!(deadlock, a3)
    end

    plt = plot(
        collect(beta_range), success,
        label = "A1: Success",
        color = :seagreen,
        xlabel = "β (heuristic exponent)",
        ylabel = "Absorption probability",
        title = "Effect of β on Markov chain absorption probabilities",
    )
    plot!(plt, collect(beta_range), stagnation,
        label = "A2: Stagnation", color = :firebrick)
    plot!(plt, collect(beta_range), deadlock,
        label = "A3: No convergence", color = :steelblue)

    savefig(plt, savepath)
    return plt
end


# ==========================================
# Figure 2: Effect of alpha on absorption probabilities
# ==========================================
function plot_alpha_change(;
        beta::Float64 = 0.2,
        rho::Float64 = 0.1,
        q_val::Float64 = 100.0,
        l_opt::Float64 = 40.0,
        l_trap::Float64 = 100.0,
        d_a_b::Float64 = 5.0,
        d_a_c::Float64 = 2.0,
        n_horizon::Int = 5,
        threshold_opt::Float64 = 0.80,
        threshold_trap::Float64 = 0.20,
        alpha_range = range(0.0, 5.0, length = 41),
        savepath::String = "results/alpha_change.png"
    )

    success    = Float64[]
    stagnation = Float64[]
    deadlock   = Float64[]

    for alpha in alpha_range
        a1, a2, a3 = markov_chain_absorption(
            alpha, beta, rho, q_val, l_opt, l_trap,
            d_a_b, d_a_c, n_horizon, threshold_opt, threshold_trap;
            verbose = false
        )
        push!(success, a1)
        push!(stagnation, a2)
        push!(deadlock, a3)
    end

    plt = plot(
        collect(alpha_range), success,
        label = "A1: Success",
        color = :seagreen,
        xlabel = "α (pheromone exponent)",
        ylabel = "Absorption probability",
        title = "Effect of α on Markov chain absorption probabilities",
    )
    plot!(plt, collect(alpha_range), stagnation,
        label = "A2: Stagnation", color = :firebrick)
    plot!(plt, collect(alpha_range), deadlock,
        label = "A3: No convergence", color = :steelblue)

    savefig(plt, savepath)
    return plt
end


# ==========================================
# Figure 3: Monte Carlo convergence to Markov chain estimate
# ==========================================
function plot_monte_carlo_accuracy(;
        alpha::Float64 = 1.0,
        beta::Float64 = 0.2,
        rho::Float64 = 0.1,
        q_val::Float64 = 100.0,
        l_opt::Float64 = 40.0,
        l_trap::Float64 = 100.0,
        d_a_b::Float64 = 5.0,
        d_a_c::Float64 = 2.0,
        n_horizon::Int = 5,
        threshold_opt::Float64 = 0.80,
        threshold_trap::Float64 = 0.20,
        trial_counts = [10, 50, 100, 500, 1_000, 5_000, 10_000, 50_000, 100_000],
        repeats::Int = 10,
        savepath::String = "results/monte_carlo_accuracy.png"
    )

    # Ground truth from the Markov chain
    a1_true, a2_true, a3_true = markov_chain_absorption(
        alpha, beta, rho, q_val, l_opt, l_trap,
        d_a_b, d_a_c, n_horizon, threshold_opt, threshold_trap;
        verbose = false
    )

    mean_abs_err_success    = Float64[]
    mean_abs_err_stagnation = Float64[]
    mean_abs_err_deadlock   = Float64[]

    for n in trial_counts
        errs_success    = Float64[]
        errs_stagnation = Float64[]
        errs_deadlock   = Float64[]

        for _ in 1:repeats
            a1, a2, a3 = monte_carlo_absorption(
                alpha, beta, rho, q_val, n_horizon,
                threshold_opt, threshold_trap, n, d_a_b, d_a_c;
                verbose = false
            )
            push!(errs_success,    abs(a1 - a1_true))
            push!(errs_stagnation, abs(a2 - a2_true))
            push!(errs_deadlock,   abs(a3 - a3_true))
        end

        push!(mean_abs_err_success,    sum(errs_success)    / repeats)
        push!(mean_abs_err_stagnation, sum(errs_stagnation) / repeats)
        push!(mean_abs_err_deadlock,   sum(errs_deadlock)   / repeats)
    end

    plt = plot(
        trial_counts, mean_abs_err_success,
        label = "A1: Success",
        color = :seagreen,
        xlabel = "Number of Monte Carlo trials",
        ylabel = "Mean absolute error vs Markov est.",
        title = "Monte Carlo convergence to Markov chain estimates",
        xscale = :log10,
        yscale = :log10,
        marker = :circle,
        markersize = 5,
    )
    plot!(plt, trial_counts, mean_abs_err_stagnation,
        label = "A2: Stagnation", color = :firebrick, marker = :circle, markersize = 5)
    plot!(plt, trial_counts, mean_abs_err_deadlock,
        label = "A3: No convergence", color = :steelblue, marker = :circle, markersize = 5)

    savefig(plt, savepath)
    return plt
end


# # ==========================================
# # Run Both (baseline single comparison)
# # ==========================================
# alpha = 1.0
# beta = 0.2
# rho = 0.1
# Q = 100.0
# L_opt = 40.0
# L_trap = 100.0
# D_A_B = 5.0
# D_A_C = 2.0
# N_horizon = 5
# threshold_opt = 0.80
# threshold_trap = 0.2
#
# markov_result = markov_chain_absorption(
#     alpha, beta, rho, Q, L_opt, L_trap,
#     D_A_B, D_A_C, N_horizon, threshold_opt, threshold_trap,
# )
#
# num_trials = 1_000_000
#
# monte_carlo_result = monte_carlo_absorption(
#     alpha, beta, rho, Q, N_horizon,
#     threshold_opt, threshold_trap, num_trials, D_A_B, D_A_C
# )
#
# println("\n--- Comparison ---")
# @printf("          A1 (Success)  A2 (Stagnation)  A3 (Deadlock)\n")
# @printf("Markov:   %.4f         %.4f             %.4f\n", markov_result...)
# @printf("Monte Carlo: %.4f      %.4f             %.4f\n", monte_carlo_result...)

# ==========================================
# Generate figures
# ==========================================
plot_beta_change()
plot_alpha_change()
plot_monte_carlo_accuracy()
