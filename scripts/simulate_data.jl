"""
Simulate all benchmark datasets using JuliaNLME.

Run from ferx-experiment/:
  julia --project=../julia-nlme scripts/simulate_data.jl
"""

using JuliaNLME, DataFrames, Random, CSV

const EXPERIMENT_DIR = dirname(@__DIR__)
const MODEL_DIR      = joinpath(EXPERIMENT_DIR, "models", "julia")
const DATA_DIR       = joinpath(EXPERIMENT_DIR, "data")

mkpath(DATA_DIR)

# ---------------------------------------------------------------------------
# Model definitions: true parameters and observation times
# ---------------------------------------------------------------------------

struct ModelSpec
    name::String
    model_file::String
    route::Symbol        # :iv or :oral
    true_theta::Vector{Float64}
    theta_names::Vector{Symbol}
    true_omega::Vector{Float64}
    omega_names::Vector{Symbol}
    true_sigma::Vector{Float64}
    sigma_names::Vector{Symbol}
    dense_times_iv::Vector{Float64}
    dense_times_oral::Vector{Float64}
end

const DENSE_TIMES_IV   = [0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 12.0, 24.0]
const DENSE_TIMES_ORAL = [0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 24.0, 48.0]

# Sparse: one from early window, one from late window
const SPARSE_WINDOWS_IV   = ([0.25, 0.5, 1.0, 2.0], [12.0, 16.0, 24.0])
const SPARSE_WINDOWS_ORAL = ([0.25, 0.5, 1.0, 2.0], [12.0, 24.0, 48.0])

const MODELS = [
    ModelSpec("1cpt_iv", "1cpt_iv.jnlme", :iv,
              [5.0, 50.0], [:TVCL, :TVV],
              [0.09, 0.09], [:ETA_CL, :ETA_V],
              [0.04], [:PROP_ERR],
              DENSE_TIMES_IV, DENSE_TIMES_ORAL),

    ModelSpec("1cpt_oral", "1cpt_oral.jnlme", :oral,
              [5.0, 50.0, 0.7], [:TVCL, :TVV, :TVKA],
              [0.09, 0.09, 0.15], [:ETA_CL, :ETA_V, :ETA_KA],
              [0.04], [:PROP_ERR],
              DENSE_TIMES_IV, DENSE_TIMES_ORAL),

    ModelSpec("2cpt_iv", "2cpt_iv.jnlme", :iv,
              [5.0, 20.0, 3.0, 40.0], [:TVCL, :TVV1, :TVQ, :TVV2],
              [0.09, 0.09, 0.09, 0.09], [:ETA_CL, :ETA_V1, :ETA_Q, :ETA_V2],
              [0.04], [:PROP_ERR],
              DENSE_TIMES_IV, DENSE_TIMES_ORAL),

    ModelSpec("2cpt_oral", "2cpt_oral.jnlme", :oral,
              [5.0, 20.0, 3.0, 40.0, 0.7], [:TVCL, :TVV1, :TVQ, :TVV2, :TVKA],
              [0.09, 0.09, 0.09, 0.09, 0.15], [:ETA_CL, :ETA_V1, :ETA_Q, :ETA_V2, :ETA_KA],
              [0.04], [:PROP_ERR],
              DENSE_TIMES_IV, DENSE_TIMES_ORAL),

    # ModelSpec("1cpt_mm_oral", "1cpt_mm_oral.jnlme", :oral,
    #           [4.0, 6.0, 12.0, 1.5], [:TVVMAX, :TVKM, :TVV, :TVKA],
    #           [0.15, 0.10], [:ETA_VMAX, :ETA_V],
    #           [0.04], [:PROP_ERR],
    #           DENSE_TIMES_IV, DENSE_TIMES_ORAL),
]

const SIZES     = Dict("small" => 20, "medium" => 100)
const SAMPLINGS = ["sparse", "dense", "mixed"]
const DOSE_AMT  = 100.0
const SEED      = 42

# ---------------------------------------------------------------------------
# Helper: create dataset template (dose + obs rows in NONMEM format)
# ---------------------------------------------------------------------------

function create_dataset(ids, dose_amt, obs_times_per_subject::Dict{Int,Vector{Float64}};
                        cmt::Int=1, rate::Float64=0.0)
    rows = []
    for id in ids
        push!(rows, (ID=id, TIME=0.0, AMT=dose_amt, DV=missing,
                     EVID=1, MDV=1, CMT=cmt, RATE=rate))
        for t in obs_times_per_subject[id]
            push!(rows, (ID=id, TIME=Float64(t), AMT=missing, DV=0.0,
                         EVID=0, MDV=0, CMT=cmt, RATE=rate))
        end
    end
    return DataFrame(rows)
end

# ---------------------------------------------------------------------------
# Helper: pick observation times per subject based on sampling schedule
# ---------------------------------------------------------------------------

function get_obs_times(n_subjects::Int, sampling::String, route::Symbol, rng::Random.AbstractRNG)
    dense_times = route == :iv ? DENSE_TIMES_IV : DENSE_TIMES_ORAL
    sparse_wins = route == :iv ? SPARSE_WINDOWS_IV : SPARSE_WINDOWS_ORAL

    times = Dict{Int, Vector{Float64}}()
    for id in 1:n_subjects
        if sampling == "dense"
            times[id] = copy(dense_times)
        elseif sampling == "sparse"
            t1 = sparse_wins[1][rand(rng, 1:length(sparse_wins[1]))]
            t2 = sparse_wins[2][rand(rng, 1:length(sparse_wins[2]))]
            times[id] = sort([t1, t2])
        elseif sampling == "mixed"
            if id <= n_subjects ÷ 2  # first half sparse
                t1 = sparse_wins[1][rand(rng, 1:length(sparse_wins[1]))]
                t2 = sparse_wins[2][rand(rng, 1:length(sparse_wins[2]))]
                times[id] = sort([t1, t2])
            else  # second half dense
                times[id] = copy(dense_times)
            end
        end
    end
    return times
end

# ---------------------------------------------------------------------------
# Main simulation loop
# ---------------------------------------------------------------------------

function main()
    total = 0
    for spec in MODELS
        model = parse_model_file(joinpath(MODEL_DIR, spec.model_file))

        true_params = ModelParameters(
            spec.true_theta, spec.theta_names,
            OmegaMatrix(spec.true_omega, spec.omega_names),
            SigmaMatrix(spec.true_sigma, spec.sigma_names)
        )

        for (size_name, n_subj) in SIZES
            for sampling in SAMPLINGS
                # Deterministic RNG per scenario
                scenario_seed = hash((spec.name, size_name, sampling, SEED))
                rng = Random.MersenneTwister(scenario_seed % typemax(UInt32))

                obs_times = get_obs_times(n_subj, sampling, spec.route, rng)
                cmt = spec.route == :iv ? 1 : 1  # both use CMT=1
                df = create_dataset(1:n_subj, DOSE_AMT, obs_times; cmt=cmt)

                # Reset RNG for simulation reproducibility
                rng2 = Random.MersenneTwister((scenario_seed + 1) % typemax(UInt32))
                sim_out = simulate(model, true_params, df; rng=rng2)

                # Replace DV in observation rows with simulated values
                obs_mask = df.EVID .== 0
                df[obs_mask, :DV] = sim_out.dv

                # Drop rows with missing DV for cleanliness, then write
                outfile = joinpath(DATA_DIR, "$(spec.name)_$(size_name)_$(sampling).csv")
                CSV.write(outfile, df; missingstring=".")
                n_obs = sum(obs_mask)
                println("  $(spec.name)_$(size_name)_$(sampling): $(n_subj) subjects, $(n_obs) obs → $(outfile)")
                total += 1
            end
        end
    end
    println("\nDone: simulated $(total) datasets in $(DATA_DIR)")
end

main()
