using Plots
using LaTeXStrings
using SpecialFunctions
using Printf
include("../src/io.jl")
include("../src/theory.jl")
include("../src/plotting.jl")
include("../src/experimental_data.jl")

setup_plot_theme(size=(580, 400), titlefont=true)

# Single time-point histograms: one figure for mRNA, one for protein, each overlaying
# lytic and lysogenic (transparent bars + matching-color Gaussian line). Protein counts
# are normalized by p_crit_scale (per species) so both curves sit relative to threshold;
# mRNA has no such threshold and stays in raw counts.
# k_txs_eff should already be MOI-scaled.
function plot_individual_histograms_at_t(hist_Ms_t, hist_Ps_t, t, k_txs_eff, k_trs, k_ps, k_dms,
                                          p_crit_scale; title="")
    norm_hist(h) = (s = sum(h); s > 0 ? h ./ s : float.(h))
    # Group probs into bins of width bw; return bin centers, density (prob/bw), and bw.
    function auto_rebin(probs; target_bins=50)
        bw = max(1, count(>(0), probs) ÷ target_bins)
        n  = length(probs)
        n_bins  = ceil(Int, n / bw)
        centers = [(b - 1) * bw + (bw - 1) / 2.0 for b in 1:n_bins]
        binned  = [sum(probs[((b-1)*bw + 1):min(b*bw, n)]) for b in 1:n_bins]
        return centers, binned ./ bw, bw  # divide by bw → probability density
    end

    colors   = [c_lytic, c_lyso]
    labels_m = [L_M_LYT, L_M_LYSO]
    labels_p = [L_P_LYT, L_P_LYSO]

    μs_m = [pred_mean_m(t, k_txs_eff[1], k_dms[1]), pred_mean_m(t, k_txs_eff[2], k_dms[2])]
    σs_m = [pred_std_m(t,  k_txs_eff[1], k_dms[1]), pred_std_m(t,  k_txs_eff[2], k_dms[2])]
    μs_p = [pred_mean_p(t, k_trs[1], k_txs_eff[1], k_dms[1], k_ps[1]),
            pred_mean_p(t, k_trs[2], k_txs_eff[2], k_dms[2], k_ps[2])]
    σs_p = [pred_std_p(t,  k_trs[1], k_txs_eff[1], k_dms[1], k_ps[1]),
            pred_std_p(t, k_trs[2], k_txs_eff[2], k_dms[2], k_ps[2])]

    p_m = plot(xlabel="mRNA count", ylabel="Probability density", title=title, xlims=(0,50))
    for (i, col) in enumerate(colors)
        c_m = collect(Float64, 0:size(hist_Ms_t, 1)-1)
        bc_m, bdens_m, bw_m = auto_rebin(norm_hist(hist_Ms_t[:, i]))
        bar!(p_m, bc_m, bdens_m; label=labels_m[i], color=col, alpha=0.45, bar_width=bw_m, lw=0.3);
        plot!(p_m, c_m, gaussian_pdf.(c_m, μs_m[i], σs_m[i]); label="Theory", color=col, lw=2);
    end

    if isnothing(findlast(hist_Ps_t[:,1].>0)) || isnothing(findlast(hist_Ps_t[:,2].>0))
        max_i = size(hist_Ps_t)[1]
    else
        max_i = max(findlast(hist_Ps_t[:,1].>0), findlast(hist_Ps_t[:,2].>0))
    end

    p_p = plot(xlabel=L"p_{\mathrm{i}}\,/\,p_{\mathrm{i}}^*", ylabel="Probability density", xlims=(0,2.5))
    for (i, col) in enumerate(colors)
        pc = p_crit_scale[i]
        c_p = collect(Float64, 0:max_i-1) ./ pc
        bc_p, bdens_p, bw_p = auto_rebin(norm_hist(hist_Ps_t[1:max_i, i]))
        bar!(p_p, bc_p ./ pc, bdens_p .* pc; label=labels_p[i], color=col, alpha=0.45, bar_width=bw_p / pc, lw=0.3);
        plot!(p_p, c_p, gaussian_pdf.(c_p, μs_p[i] / pc, σs_p[i] / pc); label="Theory", color=col, lw=2);
    end

    return p_m, p_p
end

# Mean trajectories with std ribbon, one panel per species type (mRNA / protein)
function plot_mean_trajectory(ts, mean_Ms, std_Ms, mean_Ps, std_Ps; title="", loglog=false)
    sc = loglog ? :log10 : :identity
    labels = reshape(["p_lyt", "p_lyso"], (1,2))
    colors = [c_lytic, c_lyso]'
    if loglog
        keep = ts .> 0
        ts, mean_Ms, std_Ms = ts[keep], mean_Ms[:, keep], std_Ms[:, keep]
        mean_Ps, std_Ps = mean_Ps[:, keep], std_Ps[:, keep]
        mean_Ms = nan_nonpositive(mean_Ms)
        mean_Ps = nan_nonpositive(mean_Ps)
    end
    rib_Ms = std_Ms'
    rib_Ps = std_Ps'
    p1 = plot(ts, mean_Ms', ribbon=rib_Ms, label=labels, ylabel="mRNA count", color=colors, scale=sc);
    p2 = plot(ts, mean_Ps', ribbon=rib_Ps, label=labels, ylabel="protein count", xlabel="time (min)", color=colors, scale=sc);
    if loglog
        plot!(p1, ts, mean_Ms[end,end]*(ts/ts[end]), color=c_dashed_line, linestyle=LINESTYLE_ASYMPTOTE, label=L"\sim g_{\mathrm{phage}}");
        plot!(p2, ts, mean_Ps[1,end]*(ts/ts[end]).^2, color=c_dashed_line, linestyle=LINESTYLE_ASYMPTOTE, label=L"\sim g_{\mathrm{phage}}^2");
    end
    return plot(p1, p2, layout=(2, 1), plot_title=title)
end

function plot_std_w_time(ts, std_Ms, std_Ps, k_txs, k_trs, k_ps, k_dms)
    labels = reshape(["p_lyt", "p_lyso"], (1,2))
    colors = [c_lytic, c_lyso]'
    p1=plot(ts, std_Ms', xlabel="Time [min]", ylabel="Std. mRNA", color=colors, labels=labels);
    # Simple Poisson process; variance is mean
    plot!(p1, ts, (sqrt.(k_txs[1].*ts)), color=c_dashed_line, linestyle=:dash, label="Pred. lyt");
    plot!(p1, ts, (sqrt.(k_txs[2].*ts)), color=c_dashed_line, linestyle=:dot, label="Pred. lyso");

    # For proteins, we use predictions derived from master eqn
    p2=plot(ts, std_Ps', xlabel="Time [min]", ylabel="Std. protein", color=colors, label=labels);
    plot!(p2, ts, pred_std_p.(ts, k_trs[1], k_txs[1], k_dms[1], k_ps[1]), color=c_dashed_line, linestyle=:dash, label="Pred. lyt");
    plot!(p2, ts, pred_std_p.(ts, k_trs[2], k_txs[2], k_dms[2], k_ps[2]), color=c_dashed_line, linestyle=:dot, label="Pred. lyso");
    return p1, p2
end

# p_lyso data + prediction for two k_p values (e.g. 0 vs log(2)) overlaid in one plot.
# The k_p=0 curve (data and prediction) is drawn at lower alpha to distinguish it.
function plot_p_lyso_comparison_kp(mois, p_lyso_0, p_lyso_kp, k_txs, k_trs, k_ms, k_p_val, p_crits;
                                    alpha_kp0=ALPHA_KP0_COMPARISON, title="")
    pred_0  = [pred_P_lyso(g .* k_txs, k_trs, k_ms, 0.0,     p_crits) for g in mois]
    pred_kp = [pred_P_lyso(g .* k_txs, k_trs, k_ms, k_p_val, p_crits) for g in mois]

    lbl_0  = L"k_{\mathrm{p}}=0"
    lbl_kp = L"k_{\mathrm{p}}"

    p = plot(ylims=(0., 1.), xlabel=L_G_PHAGE, ylabel=LABEL_P_LYSO_AXIS,
             xticks=0:1:8, xlims=(0, 8), size=(590, 400), title=title)
    plot!(p, mois, pred_0; color=c_lyso, alpha=alpha_kp0, label="Prediction ($lbl_0)")
    scatter!(p, mois, p_lyso_0; color=:black, alpha=alpha_kp0, label="Simulation ($lbl_0)")
    plot!(p, mois, pred_kp; color=c_lyso, label="Prediction ($lbl_kp)")
    scatter!(p, mois, p_lyso_kp; color=:black, label="Simulation ($lbl_kp)")
    return p
end

# Loads p_lyso vs MOI for one stats file; returns sorted MOIs, p_lyso values, and the
# scalars dict from the last-loaded MOI (k_txs/k_trs/k_dms/k_ps/p_crit_scale are constant
# across MOIs within a file).
function _load_p_lyso_vs_moi(fpath)
    mois = sorted_group_keys_as_floats(fpath)
    p_lyso = Float64[]
    local sc
    for MOI in mois
        _, _, _, _, _, sc = load_statistics(fpath, MOI)
        push!(p_lyso, sc[:p_lyso])
    end
    return mois, p_lyso, sc
end

# Closest value to target among vals, or nothing if none within atol.
function _closest_within(vals, target, atol)
    isempty(vals) && return nothing
    v = vals[argmin(abs.(vals .- target))]
    return abs(v - target) <= atol ? v : nothing
end

# Scans results_dir for stats files, groups them by (k_txs, k_trs, k_dms), and for every
# group that has both a k_p≈0 and a k_p≈log(2) run, saves a comparison plot under
# plots_dir/p_lysogeny_comparisons/{mRNA_degradation,no_mRNA_degradation}/.
function main_p_lyso_comparison_kp(results_dir="results/vary_MOI", plots_dir="plots/vary_MOI";
                                    kp_targets=(0.0, log(2)), atol=0.05)
    groups = Dict{Tuple{Vector{Float64},Vector{Float64},Vector{Float64}},
                  Dict{Float64,Tuple{Vector{Float64}, Vector{Float64}, Dict}}}()

    exp_data = load_zeng2010_lysogeny(series="Short cells")
    for (root, stats_files) in find_stats_files(results_dir)
        for fname in stats_files
            fpath = joinpath(root, fname)
            mois, p_lyso, sc = _load_p_lyso_vs_moi(fpath)
            isnothing(sc[:p_crit_scale]) && continue
            key = (collect(Float64, sc[:k_txs]), collect(Float64, sc[:k_trs]), collect(Float64, sc[:k_dms]))
            kp  = sc[:k_ps][2]
            g = get!(groups, key, Dict{Float64, Tuple{Vector{Float64}, Vector{Float64}, Dict}}())
            g[kp] = (mois, p_lyso, sc)
        end
    end

    for (key, g) in groups
        k_txs, k_trs, k_dms = key
        kp0 = _closest_within(collect(keys(g)), kp_targets[1], atol)
        kp1 = _closest_within(collect(keys(g)), kp_targets[2], atol)
        (isnothing(kp0) || isnothing(kp1)) && continue

        mois0, p_lyso0, sc0 = g[kp0]
        mois1, p_lyso1, sc1 = g[kp1]
        if mois0 != mois1
            @warn "MOI grids differ for ktx=$k_txs ktr=$k_trs kdm=$k_dms; skipping"
            continue
        end

        deg_subdir = degradation_subdir(k_dms)
        out_dir = joinpath(plots_dir, "p_lysogeny_comparisons", deg_subdir)
        mkpath(out_dir)

        label = param_subdir_name(k_txs, k_trs)
        all(iszero, k_dms) || (label *= "_kdm_$(join(_fmt.(k_dms), "_"))")

        plt = plot_p_lyso_comparison_kp(mois1, p_lyso0, p_lyso1, k_txs, k_trs, k_dms, kp1, sc1[:p_crit_scale])
        savefig(plt, joinpath(out_dir, "$(label)_p_lyso_kp_comparison.pdf"))
        scatter!(plt, exp_data.MOI, exp_data.pct_lysogeny./100, label="Zeng et al.", yerror=exp_data.sem_pct./100, markerfillalpha=0.2, markercolor=:white, markerstrokecolor=:black, marker=:diamond)
        savefig(plt, joinpath(out_dir, "$(label)_p_lyso_kp_comparison_with_zeng.pdf"))
    end
end

function main(results_dir="results/vary_MOI", plots_dir="plots/vary_MOI")
    for (root, stats_files) in find_stats_files(results_dir)
        base_out_dir = joinpath(plots_dir, relpath(root, results_dir))

        for fname in stats_files
            fpath = joinpath(root, fname)
            stem  = splitext(fname)[1]

            # one subdirectory per parameter set, with subsubdirs by plot type
            param_dir     = joinpath(base_out_dir, stem)
            means_dir     = joinpath(param_dir, "means_over_time")
            variances_dir  = joinpath(param_dir, "variances_over_time")
            hist_dir       = joinpath(param_dir, "histograms")
            mkpath.([means_dir, variances_dir, hist_dir])

            mois = sorted_group_keys_as_floats(fpath)

            for MOI in mois
                ts, mean_Ms, std_Ms, mean_Ps, std_Ps, sc = load_statistics(fpath, MOI)
                k_txs_eff = MOI .* sc[:k_txs]

                plt = plot_mean_trajectory(ts, mean_Ms, std_Ms, mean_Ps, std_Ps; title="MOI = $MOI")
                savefig(plt, joinpath(means_dir, "$(stem)_MOI$(MOI)_trajectory.pdf"))

                p1_std, p2_std = plot_std_w_time(ts, std_Ms, std_Ps, k_txs_eff, sc[:k_trs], sc[:k_ps], sc[:k_dms])
                savefig(plot(p1_std, p2_std, layout=(2,1), plot_title="MOI = $MOI"),
                        joinpath(variances_dir, "$(stem)_MOI$(MOI)_std_over_time.pdf"))

                if !isempty(sc[:hist_ts])
                    for (hi, t) in enumerate(sc[:hist_ts])
                        t_str = replace(@sprintf("%.4g", t), "." => "p")
                        plt_m, plt_p = plot_individual_histograms_at_t(
                            sc[:hist_Ms][:, :, hi], sc[:hist_Ps][:, :, hi],
                            t, k_txs_eff, sc[:k_trs], sc[:k_ps], sc[:k_dms], sc[:p_crit_scale];
                            title="MOI=$MOI, t=$(@sprintf("%.4g", t))")
                        savefig(plt_m, joinpath(hist_dir, "$(stem)_MOI$(MOI)_t$(t_str)_mRNA_hist.pdf"))
                        savefig(plt_p, joinpath(hist_dir, "$(stem)_MOI$(MOI)_t$(t_str)_protein_hist.pdf"))
                    end
                end
            end
        end
    end
end

main()
main_p_lyso_comparison_kp()
