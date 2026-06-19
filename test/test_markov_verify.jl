# monte carlo sims
using AntColonyModels
using Profile
using Printf

D_A_B = 3.0
D_A_C = 2.0
m = 5

distances_a280 = fill(Inf, 4, 4)
# for i in 1:4 distances_a280[i,i] = 0.0 end

# Optimal: 1→2→3→4→1 = 3.0 + 10.0 + 13.5 + 13.5 = 40.0
distances_a280[1, 2] = 3.0
distances_a280[2, 3] = 10.0
distances_a280[3, 4] = 13.5
distances_a280[4, 1] = 13.5

# Trap: 1→4→3→2→1 = 2.0 + 44.0 + 44.0 + 10.0 = 100.0
distances_a280[1, 4] = 2.0
distances_a280[4, 3] = 44.0
distances_a280[3, 2] = 44.0
distances_a280[2, 1] = 10.0

# ==========================================
# 2. Monte Carlo Execution Loop
# ==========================================
const NUM_TRIALS = 200000
const THRESHOLD_OPT = 0.80
const THRESHOLD_TRAP = 0.20

success_count = 0     # A1
stagnation_count = 0  # A2
deadlock_count = 0    # A3

println("Running $NUM_TRIALS Monte Carlo simulations...")

for trial in 1:NUM_TRIALS
    # aco is called like this:
    # Fix 1: match BETA
    runtime_data, best_path = ant_system_optimisation_and_visualisation_simplified(
                                                                                   distances_a280,
                                                                                   1.0,    # α
                                                                                   1.2,    # β (was 1.0, must match Markov chain BETA = 0.2)
                                                                                   0.1,    # ρ
                                                                                   100.0,  # Q
                                                                                   m,
                                                                                   1.0,
                                                                                   1
                                                                                  )

    # Fix 2: read final pheromones after all updates are captured
    # (requires fixing snapshot timing in AntColonyModels — move copy() to after update_pheromones!)
    final_pheromones = runtime_data.pheromone_record[end]
    # ==========================================
    # 3. Analysis & State Mapping
    # ==========================================
    # runtime_data.pheromone_record[m] will be useful
    # The record includes the initial state at index 1, so after 'm' iterations, 
    # the final matrix is at the end of the array.
    
    # Extract the pheromone levels strictly on the first branching edges
    tau_opt = final_pheromones[1, 2]   # Edge A -> B
    tau_trap = final_pheromones[1, 4]  # Edge A -> C
    
    # Calculate the ratio exactly as the Markov Chain did
    ratio = tau_opt / (tau_opt + tau_trap)
    
    # Categorize into our 3 Absorbing States
    if ratio >= THRESHOLD_OPT
        global success_count += 1
    elseif ratio <= THRESHOLD_TRAP
        global stagnation_count += 1
    else
        global deadlock_count += 1
    end
end

# ==========================================
# 4. Empirical Results Output
# ==========================================
println("\n--- Monte Carlo Empirical Probabilities ---")
@printf("Probability of Success (A1): %.4f\n", success_count / NUM_TRIALS)
@printf("Probability of Stagnation (A2): %.4f\n", stagnation_count / NUM_TRIALS)
@printf("Probability of Deadlock (A3): %.4f\n", deadlock_count / NUM_TRIALS)

println("\nCompare these directly to the matrix absorption row B[1, :]!")

