"""
Collect and unify results from all three engines into a comparison table.

Run from ferx-experiment/:
  julia --project=../julia-nlme scripts/collect_results.jl
"""

using DataFrames, CSV

const EXPERIMENT_DIR = dirname(@__DIR__)
const RESULTS_DIR    = joinpath(EXPERIMENT_DIR, "results")
const ANALYSIS_DIR   = joinpath(EXPERIMENT_DIR, "analysis")

mkpath(ANALYSIS_DIR)

# ---------------------------------------------------------------------------
# Parse Julia results (summary.txt key=value format)
# ---------------------------------------------------------------------------

function parse_julia_result(scenario_dir::String)
    summary_file = joinpath(scenario_dir, "summary.txt")
    isfile(summary_file) || return nothing

    d = Dict{String, String}()
    for line in readlines(summary_file)
        m = match(r"^([^=]+)=(.*)$", line)
        m !== nothing && (d[m[1]] = m[2])
    end
    return d
end

# ---------------------------------------------------------------------------
# Parse ferx-nlme results (YAML fit file + timing)
# ---------------------------------------------------------------------------

function parse_ferx_result(scenario_dir::String)
    # Find the *-fit.yaml file
    yaml_files = filter(f -> endswith(f, "-fit.yaml"), readdir(scenario_dir))
    isempty(yaml_files) && return nothing

    yaml_path = joinpath(scenario_dir, yaml_files[1])
    d = Dict{String, String}()
    d["engine"] = "ferx"

    current_section = ""
    for line in readlines(yaml_path)
        stripped = strip(line)
        isempty(stripped) && continue

        # Top-level scalar fields
        for key in ["converged", "ofv", "aic", "bic", "n_subjects", "n_obs",
                     "n_parameters", "n_iterations", "interaction"]
            m = match(Regex("^$(key):\\s*(.+)"), stripped)
            if m !== nothing
                d[key] = m[1]
            end
        end

        # Section headers
        if startswith(stripped, "theta:")
            current_section = "theta"
            continue
        elseif startswith(stripped, "omega_diagonal:")
            current_section = "omega"
            continue
        elseif startswith(stripped, "sigma:")
            current_section = "sigma"
            continue
        elseif startswith(stripped, "se_theta:")
            current_section = "se_theta"
            continue
        elseif startswith(stripped, "se_omega:")
            current_section = "se_omega"
            continue
        elseif startswith(stripped, "se_sigma:")
            current_section = "se_sigma"
            continue
        elseif startswith(stripped, "covariance_matrix:") || startswith(stripped, "warnings:")
            current_section = ""
            continue
        end

        # Parse name: value under sections
        m = match(r"^\s*(\w+):\s*([\d.eE+-]+)", stripped)
        if m !== nothing && current_section != ""
            d["$(current_section)_$(m[1])"] = m[2]
        end
    end

    # Check covariance success
    has_se = any(k -> startswith(k, "se_theta_"), keys(d))
    d["covariance_ok"] = string(has_se)

    # Read timing from *-timing.txt (written by ferx binary, high precision)
    timing_files = filter(f -> endswith(f, "-timing.txt"), readdir(scenario_dir))
    for tf in timing_files
        for line in readlines(joinpath(scenario_dir, tf))
            m = match(r"elapsed_seconds=([\d.]+)", line)
            m !== nothing && (d["runtime_seconds"] = m[1])
        end
    end

    return d
end

# ---------------------------------------------------------------------------
# Parse NONMEM results (.lst and .ext files)
# ---------------------------------------------------------------------------

function parse_nonmem_result(scenario_dir::String)
    lst_file = joinpath(scenario_dir, "run.lst")
    isfile(lst_file) || return nothing

    d = Dict{String, String}()
    d["engine"] = "nonmem"

    lst_content = read(lst_file, String)

    # Check convergence
    d["converged"] = string(occursin("MINIMIZATION SUCCESSFUL", lst_content))

    # Extract OFV
    m = match(r"MINIMUM VALUE OF OBJECTIVE FUNCTION\s*=\s*([\d.eE+-]+)", lst_content)
    if m !== nothing
        d["ofv"] = m[1]
    else
        # Try alternate format
        m = match(r"#OBJV:\s*\*+\s+([\d.eE+-]+)", lst_content)
        m !== nothing && (d["ofv"] = m[1])
    end

    # Check covariance step
    d["covariance_ok"] = string(occursin("Elapsed covariance", lst_content) &&
                                 !occursin("COVARIANCE STEP ABORTED", lst_content))

    # Parse .ext file for final estimates
    ext_file = joinpath(scenario_dir, "run.ext")
    if isfile(ext_file)
        lines = readlines(ext_file)
        # Find the final estimates line (ITERATION = -1000000000)
        for line in lines
            fields = split(strip(line))
            length(fields) > 1 || continue
            if fields[1] == "-1000000000"
                # Fields after iteration: THETA(1), THETA(2), ..., SIGMA, OMEGA, OBJ
                # The exact layout depends on the model; we store raw values
                d["ext_final_line"] = line
                break
            end
        end
    end

    # Parse theta estimates from lst
    theta_idx = 1
    in_theta = false
    for line in split(lst_content, '\n')
        if occursin("THETA - VECTOR OF FIXED EFFECTS PARAMETERS", line)
            in_theta = true
            continue
        end
        if in_theta && occursin("TH", line)
            # Parse "TH 1" style lines
            m = match(r"^\s*TH\s+\d+\s+([\d.eE+-]+)", line)
            if m !== nothing
                d["theta_$theta_idx"] = m[1]
                theta_idx += 1
            end
        end
        if in_theta && (occursin("OMEGA", line) || occursin("ETA", line))
            in_theta = false
        end
    end

    # Parse precise timing from NONMEM .lst (estimation + covariance)
    est_time = 0.0
    cov_time = 0.0
    for m_time in eachmatch(r"Elapsed estimation\s+time in seconds:\s+([\d.]+)", lst_content)
        est_time = parse(Float64, m_time[1])
    end
    for m_time in eachmatch(r"Elapsed covariance\s+time in seconds:\s+([\d.]+)", lst_content)
        cov_time = parse(Float64, m_time[1])
    end
    d["runtime_seconds"] = string(est_time + cov_time)
    d["runtime_estimation"] = string(est_time)
    d["runtime_covariance"] = string(cov_time)

    # Count subjects and observations from data
    data_file = joinpath(scenario_dir, "data.csv")
    if isfile(data_file)
        df = CSV.read(data_file, DataFrame; missingstring=".")
        d["n_subjects"] = string(length(unique(df.ID)))
        d["n_obs"] = string(sum(coalesce.(df.EVID, 0) .== 0))
    end

    return d
end

# ---------------------------------------------------------------------------
# Main collection
# ---------------------------------------------------------------------------

function main()
    rows = Dict{String, Any}[]

    for engine in ["julia", "ferx", "nonmem", "nlmixr2"]
        engine_dir = joinpath(RESULTS_DIR, engine)
        isdir(engine_dir) || continue

        for scenario in readdir(engine_dir)
            scenario_dir = joinpath(engine_dir, scenario)
            isdir(scenario_dir) || continue

            # Parse scenario name: model_size_sampling
            parts = split(scenario, '_')
            length(parts) >= 3 || continue

            # Model name may contain underscores (e.g., 1cpt_mm_oral)
            # Find size marker (small/medium)
            size_idx = findfirst(p -> p in ["small", "medium", "large"], parts)
            size_idx === nothing && continue

            model_name = join(parts[1:size_idx-1], '_')
            size_name  = parts[size_idx]
            sampling   = join(parts[size_idx+1:end], '_')

            d = if engine == "julia" || engine == "nlmixr2"
                parse_julia_result(scenario_dir)  # same key=value format
            elseif engine == "ferx"
                parse_ferx_result(scenario_dir)
            elseif engine == "nonmem"
                parse_nonmem_result(scenario_dir)
            else
                nothing
            end

            d === nothing && continue

            row = Dict{String, Any}(
                "scenario"       => scenario,
                "model"          => model_name,
                "size"           => size_name,
                "sampling"       => sampling,
                "engine"         => engine,
                "converged"      => get(d, "converged", ""),
                "ofv"            => get(d, "ofv", ""),
                "aic"            => get(d, "aic", ""),
                "bic"            => get(d, "bic", ""),
                "n_subjects"     => get(d, "n_subjects", ""),
                "n_obs"          => get(d, "n_obs", ""),
                "n_parameters"   => get(d, "n_parameters", ""),
                "n_iterations"   => get(d, "n_iterations", ""),
                "covariance_ok"  => get(d, "covariance_ok", ""),
                "runtime_seconds"=> get(d, "runtime_seconds", ""),
            )

            push!(rows, row)
        end
    end

    if isempty(rows)
        println("No results found. Run the fits first.")
        return
    end

    df = DataFrame(rows)
    sort!(df, [:model, :size, :sampling, :engine])

    outfile = joinpath(ANALYSIS_DIR, "summary.csv")
    CSV.write(outfile, df)
    println("Collected $(nrow(df)) results → $outfile")
    println("")

    # Print comparison table
    println("=== Summary ===")
    println("")
    for gdf in groupby(df, [:model, :size, :sampling])
        scenario = "$(gdf.model[1])_$(gdf.size[1])_$(gdf.sampling[1])"
        println("--- $scenario ---")
        for row in eachrow(gdf)
            conv = row.converged == "true" ? "OK" : "FAIL"
            ofv_str = row.ofv != "" ? "OFV=$(row.ofv)" : "OFV=N/A"
            rt_str = row.runtime_seconds != "" ? "$(row.runtime_seconds)s" : "N/A"
            cov_str = row.covariance_ok == "true" ? "cov=OK" : "cov=FAIL"
            println("  $(rpad(row.engine, 8)) $(conv)  $(ofv_str)  $(cov_str)  $(rt_str)")
        end
        println("")
    end
end

main()
