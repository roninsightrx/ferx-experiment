"""
Fit a single scenario with JuliaNLME and write results.

Usage:
  julia --project=../julia-nlme scripts/fit_julia.jl <model_name> <data_csv> <output_dir>

Example:
  julia --project=../julia-nlme scripts/fit_julia.jl 1cpt_iv data/1cpt_iv_small_sparse.csv results/julia/1cpt_iv_small_sparse
"""

using JuliaNLME, DataFrames, CSV, Dates

const EXPERIMENT_DIR = dirname(@__DIR__)
const MODEL_DIR      = joinpath(EXPERIMENT_DIR, "models", "julia")

# ---------------------------------------------------------------------------
# Initial estimates (same as config.toml, 1.5× true values)
# ---------------------------------------------------------------------------

const INIT_PARAMS = Dict(
    "1cpt_iv" => (
        theta = [7.5, 75.0],
        theta_names = [:TVCL, :TVV],
        omega = [0.135, 0.135],
        omega_names = [:ETA_CL, :ETA_V],
        sigma = [0.06],
        sigma_names = [:PROP_ERR],
        interaction = false
    ),
    "1cpt_oral" => (
        theta = [7.5, 75.0, 1.05],
        theta_names = [:TVCL, :TVV, :TVKA],
        omega = [0.135, 0.135, 0.225],
        omega_names = [:ETA_CL, :ETA_V, :ETA_KA],
        sigma = [0.06],
        sigma_names = [:PROP_ERR],
        interaction = false
    ),
    "2cpt_iv" => (
        theta = [7.5, 30.0, 4.5, 60.0],
        theta_names = [:TVCL, :TVV1, :TVQ, :TVV2],
        omega = [0.135, 0.135, 0.135, 0.135],
        omega_names = [:ETA_CL, :ETA_V1, :ETA_Q, :ETA_V2],
        sigma = [0.06],
        sigma_names = [:PROP_ERR],
        interaction = false
    ),
    "2cpt_oral" => (
        theta = [7.5, 30.0, 4.5, 60.0, 1.05],
        theta_names = [:TVCL, :TVV1, :TVQ, :TVV2, :TVKA],
        omega = [0.135, 0.135, 0.135, 0.135, 0.225],
        omega_names = [:ETA_CL, :ETA_V1, :ETA_Q, :ETA_V2, :ETA_KA],
        sigma = [0.06],
        sigma_names = [:PROP_ERR],
        interaction = false
    ),
    # "1cpt_mm_oral" => (
    #     theta = [6.0, 9.0, 18.0, 2.25],
    #     theta_names = [:TVVMAX, :TVKM, :TVV, :TVKA],
    #     omega = [0.225, 0.15],
    #     omega_names = [:ETA_VMAX, :ETA_V],
    #     sigma = [0.06],
    #     sigma_names = [:PROP_ERR],
    #     interaction = true
    # ),
)

function main()
    if length(ARGS) < 3
        println(stderr, "Usage: fit_julia.jl <model_name> <data_csv> <output_dir> [nthreads]")
        exit(1)
    end

    model_name = ARGS[1]
    data_csv   = ARGS[2]
    output_dir = ARGS[3]
    nthreads   = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 1

    mkpath(output_dir)

    # Load model and data
    model_file = joinpath(MODEL_DIR, "$(model_name).jnlme")
    model = parse_model_file(model_file)
    data_path = startswith(data_csv, "/") ? data_csv : joinpath(EXPERIMENT_DIR, data_csv)
    population = read_data(data_path)

    # Build initial parameters
    spec = INIT_PARAMS[model_name]
    init_params = ModelParameters(
        spec.theta, spec.theta_names,
        OmegaMatrix(spec.omega, spec.omega_names),
        SigmaMatrix(spec.sigma, spec.sigma_names)
    )

    # Warm-up: run a tiny fit to trigger JIT compilation of the full code path
    println("Warming up JIT...")
    warmup_df = DataFrame(
        ID = [1,1,1,2,2,2],
        TIME = [0.0, 1.0, 4.0, 0.0, 1.0, 4.0],
        AMT = [100.0, missing, missing, 100.0, missing, missing],
        DV = [missing, 1.0, 0.5, missing, 1.2, 0.4],
        EVID = [1, 0, 0, 1, 0, 0],
        MDV = [1, 0, 0, 1, 0, 0],
        CMT = [1, 1, 1, 1, 1, 1],
        RATE = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    )
    warmup_pop = read_data(warmup_df)
    fit(model, warmup_pop, init_params;
        outer_maxiter=5, run_covariance_step=false,
        interaction=spec.interaction, optimizer=:LD_SLSQP,
        nthreads=nthreads, verbose=false)
    println("Warm-up done, starting timed fit...")

    # Timed fit (JIT-free)
    # Note: Julia uses ForwardDiff for exact gradients, so the local optimizer
    # (LD_SLSQP) works well from initial estimates. Global search is not needed
    # and can be counterproductive (CRS2 may find degenerate basins).
    println("Using $(nthreads) thread(s)")
    t_start = time()
    result = fit(model, population, init_params;
                 outer_maxiter=500,
                 run_covariance_step=true,
                 interaction=spec.interaction,
                 optimizer=:LD_SLSQP,
                 global_search=false,
                 nthreads=nthreads,
                 verbose=true)
    elapsed = time() - t_start

    # Print summary
    print_results(result)

    # Write parameter table
    ptab = parameter_table(result)
    CSV.write(joinpath(output_dir, "params.csv"), ptab)

    # Write sdtab
    tab = sdtab(result, population)
    CSV.write(joinpath(output_dir, "sdtab.csv"), tab)

    # Write summary JSON-like file
    cov_ok = result.se_theta !== nothing && all(isfinite, result.se_theta)
    open(joinpath(output_dir, "summary.txt"), "w") do io
        println(io, "model=$(model_name)")
        println(io, "converged=$(result.converged)")
        println(io, "ofv=$(result.ofv)")
        println(io, "aic=$(result.aic)")
        println(io, "bic=$(result.bic)")
        println(io, "n_subjects=$(result.n_subjects)")
        println(io, "n_obs=$(result.n_obs)")
        println(io, "n_parameters=$(result.n_parameters)")
        println(io, "n_iterations=$(result.n_iterations)")
        println(io, "interaction=$(result.interaction)")
        println(io, "covariance_ok=$(cov_ok)")
        println(io, "runtime_seconds=$(round(elapsed; digits=2))")
        println(io, "engine=julia")
        println(io, "timestamp=$(Dates.now())")

        # Theta estimates
        for (i, name) in enumerate(spec.theta_names)
            println(io, "theta_$(name)=$(result.theta[i])")
        end

        # Omega estimates (diagonal)
        omega_diag = [result.omega[i,i] for i in 1:size(result.omega, 1)]
        for (i, name) in enumerate(spec.omega_names)
            println(io, "omega_$(name)=$(omega_diag[i])")
        end

        # Sigma estimates
        for (i, name) in enumerate(spec.sigma_names)
            println(io, "sigma_$(name)=$(result.sigma[i])")
        end

        # Standard errors
        if result.se_theta !== nothing
            for (i, name) in enumerate(spec.theta_names)
                println(io, "se_theta_$(name)=$(result.se_theta[i])")
            end
        end
        if result.se_omega !== nothing
            for (i, name) in enumerate(spec.omega_names)
                println(io, "se_omega_$(name)=$(result.se_omega[i])")
            end
        end
        if result.se_sigma !== nothing
            for (i, name) in enumerate(spec.sigma_names)
                println(io, "se_sigma_$(name)=$(result.se_sigma[i])")
            end
        end
    end

    println("\nResults written to $(output_dir)/")
    println("  params.csv, sdtab.csv, summary.txt")
    println("  Runtime: $(round(elapsed; digits=2))s")
end

main()
