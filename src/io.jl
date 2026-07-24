using HDF5
using Printf

_fmt(x) = @sprintf("%.4g", x)

# "no_mRNA_degradation" if all rates are zero, else "mRNA_degradation".
degradation_subdir(k_dms) = all(iszero, k_dms) ? "no_mRNA_degradation" : "mRNA_degradation"

# "ktx_<...>_ktr_<...>" grouping-subdirectory name shared by the vary_MOI_kp
# and vary_t2 plotting scripts (k_txs/k_trs only; distinct from the full
# per-file name built by _make_filepath, which also encodes k_p/k_dm).
param_subdir_name(k_txs, k_trs) = "ktx_$(join(_fmt.(k_txs), "_"))_ktr_$(join(_fmt.(k_trs), "_"))"

# Sorted Float64 values parsed from HDF5 top-level group keys of the form
# "<prefix>_<float>" (e.g. "MOI_2.5" or "tswitch_1.2").
function sorted_group_keys_as_floats(fpath::String; field_index::Int=2)
    h5open(fpath, "r") do f
        sort([parse(Float64, split(k, "_")[field_index]) for k in keys(f)])
    end
end

# Walks results_dir and returns (root, filenames) pairs for directories
# containing files that start with prefix and end in ".h5".
function find_stats_files(results_dir::String; prefix::String="stats_")
    out = Tuple{String,Vector{String}}[]
    for (root, _, files) in walkdir(results_dir)
        stats_files = filter(f -> startswith(f, prefix) && endswith(f, ".h5"), files)
        isempty(stats_files) || push!(out, (root, stats_files))
    end
    return out
end

function _make_filepath(out_dir, k_txs, k_trs, k_ps, k_dms; prefix="")
    subdir = degradation_subdir(k_dms)
    ktx_str = join(_fmt.(k_txs), "_")
    fname = "ktx_$(ktx_str)_ktr_$(join(_fmt.(k_trs), "_"))_kp_$(_fmt(k_ps[2]))"
    if !all(iszero, k_dms)
        fname *= "_kdm_$(join(_fmt.(k_dms), "_"))"
    end
    isempty(prefix) || (fname = prefix * "_" * fname)
    return joinpath(out_dir, subdir, fname * ".h5")
end

# Save one trajectory (one MOI) as a group in the parameter-named HDF5 file.
# k_txs should be the base (MOI=1) rates; MOI is stored as an attribute.
function save_trajectory(out_dir, k_txs, k_trs, k_ps, k_dms, MOI, ts, Ps, Ms)
    fpath = _make_filepath(out_dir, k_txs, k_trs, k_ps, k_dms)
    mkpath(dirname(fpath))
    h5open(fpath, "cw") do f
        grp_name = "MOI_$(_fmt(MOI))"
        haskey(f, grp_name) && delete_object(f, grp_name)
        grp = create_group(f, grp_name)
        grp["ts"] = ts
        grp["Ms"] = Ms
        grp["Ps"] = Ps
        attributes(grp)["MOI"]   = MOI
        attributes(grp)["k_txs"] = collect(Float64.(k_txs))
        attributes(grp)["k_trs"] = collect(Float64.(k_trs))
        attributes(grp)["k_ps"]  = collect(Float64.(k_ps))
        attributes(grp)["k_dms"] = collect(Float64.(k_dms))
    end
end

# Load one trajectory. Returns (ts, Ps, Ms, params) where params is a Dict of
# the simulation parameters stored as attributes.
function load_trajectory(fpath::String, MOI::Real)
    h5open(fpath, "r") do f
        grp = f["MOI_$(_fmt(MOI))"]
        ts = read(grp, "ts")
        Ms = read(grp, "Ms")
        Ps = read(grp, "Ps")
        params = Dict(
            :MOI   => read_attribute(grp, "MOI"),
            :k_txs => read_attribute(grp, "k_txs"),
            :k_trs => read_attribute(grp, "k_trs"),
            :k_ps  => read_attribute(grp, "k_ps"),
            :k_dms => read_attribute(grp, "k_dms"),
        )
        return ts, Ms, Ps, params
    end
end

# Save averaged statistics (one MOI) as a group in a stats-prefixed HDF5 file.
# Trajectory arrays (mean/std of Ms and Ps) are stored as datasets; scalar
# statistics and rate parameters are stored as group attributes.
function save_statistics(out_dir, k_txs, k_trs, k_ps, k_dms, MOI, p_crit_scale, stats)
    fpath = _make_filepath(out_dir, k_txs, k_trs, k_ps, k_dms; prefix="stats")
    mkpath(dirname(fpath))
    h5open(fpath, "cw") do f
        grp_name = "MOI_$(_fmt(MOI))"
        haskey(f, grp_name) && delete_object(f, grp_name)
        grp = create_group(f, grp_name)
        grp["ts"]      = collect(stats.ts)
        grp["mean_Ms"] = stats.mean_Ms
        grp["std_Ms"]  = stats.std_Ms
        grp["mean_Ps"] = stats.mean_Ps
        grp["std_Ps"]  = stats.std_Ps
        a = attributes(grp)
        a["MOI"]          = MOI
        a["N_sims"]       = stats.N_sims
        a["p_lyso"]       = stats.p_lyso
        a["mean_tx"]      = stats.mean_tx
        a["std_tx"]       = stats.std_tx
        a["mean_t_lyt"]   = stats.mean_t_lyt
        a["std_t_lyt"]    = stats.std_t_lyt
        a["mean_t_lyso"]  = stats.mean_t_lyso
        a["std_t_lyso"]   = stats.std_t_lyso

        a["k_txs"]             = collect(Float64.(k_txs))
        a["k_trs"]        = collect(Float64.(k_trs))
        a["k_ps"]         = collect(Float64.(k_ps))
        a["k_dms"]        = collect(Float64.(k_dms))
        a["p_crit_scale"] = collect(Float64.(p_crit_scale))

        if hasproperty(stats, :hist_ts) && !isempty(stats.hist_ts)
            grp["hist_ts"] = collect(stats.hist_ts)
            grp["hist_Ms"] = stats.hist_Ms
            grp["hist_Ps"] = stats.hist_Ps
        end
    end
end

# Load averaged statistics. Returns (ts, mean_Ms, std_Ms, mean_Ps, std_Ps, scalars)
# where scalars is a Dict containing all scalar statistics and rate parameters.
function load_statistics(fpath::String, MOI::Real)
    h5open(fpath, "r") do f
        grp = f["MOI_$(_fmt(MOI))"]
        ts      = read(grp, "ts")
        mean_Ms = read(grp, "mean_Ms")
        std_Ms  = read(grp, "std_Ms")
        mean_Ps = read(grp, "mean_Ps")
        std_Ps  = read(grp, "std_Ps")
        scalars = Dict(
            :MOI          => read_attribute(grp, "MOI"),
            :N_sims       => read_attribute(grp, "N_sims"),
            :p_lyso       => read_attribute(grp, "p_lyso"),
            :mean_tx      => read_attribute(grp, "mean_tx"),
            :std_tx       => read_attribute(grp, "std_tx"),
            :mean_t_lyt   => read_attribute(grp, "mean_t_lyt"),
            :std_t_lyt    => read_attribute(grp, "std_t_lyt"),
            :mean_t_lyso  => read_attribute(grp, "mean_t_lyso"),
            :std_t_lyso   => read_attribute(grp, "std_t_lyso"),
            :k_txs        => read_attribute(grp, "k_txs"),
            :k_trs        => read_attribute(grp, "k_trs"),
            :k_ps         => read_attribute(grp, "k_ps"),
            :k_dms        => read_attribute(grp, "k_dms"),
            :p_crit_scale => haskey(attributes(grp), "p_crit_scale") ? read_attribute(grp, "p_crit_scale") : nothing,
        )
        if haskey(grp, "hist_ts")
            scalars[:hist_ts] = read(grp, "hist_ts")
            scalars[:hist_Ms] = read(grp, "hist_Ms")
            scalars[:hist_Ps] = read(grp, "hist_Ps")
        else
            scalars[:hist_ts] = Float64[]
            scalars[:hist_Ms] = zeros(Float64, 0, 0, 0)
            scalars[:hist_Ps] = zeros(Float64, 0, 0, 0)
        end
        return ts, mean_Ms, std_Ms, mean_Ps, std_Ps, scalars
    end
end

# ── t_switch sweep variants ────────────────────────────────────────────────────

function _make_filepath_tswitch(out_dir, k_txs_pre, k_txs_post, k_trs, k_ps, k_dms; prefix="")
    subdir = degradation_subdir(k_dms)
    fname = "ktx_pre_$(join(_fmt.(k_txs_pre), "_"))_post_$(join(_fmt.(k_txs_post), "_"))_ktr_$(join(_fmt.(k_trs), "_"))_kp_$(_fmt(k_ps[2]))"
    if !all(iszero, k_dms)
        fname *= "_kdm_$(join(_fmt.(k_dms), "_"))"
    end
    isempty(prefix) || (fname = prefix * "_" * fname)
    return joinpath(out_dir, subdir, fname * ".h5")
end

function save_statistics_tswitch(out_dir, k_txs_pre, k_txs_post, k_trs, k_ps, k_dms, t_switch, p_crit_scale, stats)
    fpath = _make_filepath_tswitch(out_dir, k_txs_pre, k_txs_post, k_trs, k_ps, k_dms; prefix="stats_tswitch")
    mkpath(dirname(fpath))
    h5open(fpath, "cw") do f
        grp_name = "tswitch_$(_fmt(t_switch))"
        haskey(f, grp_name) && delete_object(f, grp_name)
        grp = create_group(f, grp_name)
        grp["ts"]      = collect(stats.ts)
        grp["mean_Ms"] = stats.mean_Ms
        grp["std_Ms"]  = stats.std_Ms
        grp["mean_Ps"] = stats.mean_Ps
        grp["std_Ps"]  = stats.std_Ps
        a = attributes(grp)
        a["t_switch"]     = t_switch
        a["N_sims"]       = stats.N_sims
        a["p_lyso"]       = stats.p_lyso
        a["mean_tx"]      = stats.mean_tx;     a["std_tx"]      = stats.std_tx
        a["mean_t_lyt"]   = stats.mean_t_lyt;  a["std_t_lyt"]   = stats.std_t_lyt
        a["mean_t_lyso"]  = stats.mean_t_lyso; a["std_t_lyso"]  = stats.std_t_lyso
        a["k_txs_pre"]    = collect(Float64.(k_txs_pre))
        a["k_txs_post"]   = collect(Float64.(k_txs_post))
        a["k_trs"]        = collect(Float64.(k_trs))
        a["k_ps"]         = collect(Float64.(k_ps))
        a["k_dms"]        = collect(Float64.(k_dms))
        a["p_crit_scale"] = collect(Float64.(p_crit_scale))
    end
end

function load_statistics_tswitch(fpath::String, t_switch::Float64)
    h5open(fpath, "r") do f
        grp = f["tswitch_$(_fmt(t_switch))"]
        ts      = read(grp, "ts")
        mean_Ms = read(grp, "mean_Ms")
        std_Ms  = read(grp, "std_Ms")
        mean_Ps = read(grp, "mean_Ps")
        std_Ps  = read(grp, "std_Ps")
        scalars = Dict(
            :t_switch     => read_attribute(grp, "t_switch"),
            :N_sims       => read_attribute(grp, "N_sims"),
            :p_lyso       => read_attribute(grp, "p_lyso"),
            :mean_tx      => read_attribute(grp, "mean_tx"),     :std_tx      => read_attribute(grp, "std_tx"),
            :mean_t_lyt   => read_attribute(grp, "mean_t_lyt"),  :std_t_lyt   => read_attribute(grp, "std_t_lyt"),
            :mean_t_lyso  => read_attribute(grp, "mean_t_lyso"), :std_t_lyso  => read_attribute(grp, "std_t_lyso"),
            :k_txs_pre    => read_attribute(grp, "k_txs_pre"),
            :k_txs_post   => read_attribute(grp, "k_txs_post"),
            :k_trs        => read_attribute(grp, "k_trs"),
            :k_ps         => read_attribute(grp, "k_ps"),
            :k_dms        => read_attribute(grp, "k_dms"),
            :p_crit_scale => haskey(attributes(grp), "p_crit_scale") ? read_attribute(grp, "p_crit_scale") : nothing,
        )
        return ts, mean_Ms, std_Ms, mean_Ps, std_Ps, scalars
    end
end
