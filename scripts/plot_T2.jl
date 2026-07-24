using Plots
using LaTeXStrings
include("../src/io.jl")
include("../src/theory.jl")
include("../src/plotting.jl")

setup_plot_theme(size=(580, 400))

# Scalar statistics vs t_switch, 2×2 panel.
function plot_scalars_tswitch(t_switches, mean_tx, std_tx, mean_t_lyt, std_t_lyt,
                               mean_t_lyso, std_t_lyso, p_lyso;
                               t_pred_lyt=nothing, t_pred_lyso=nothing,
                               p_moi1=nothing, p_moi2=nothing, loglog=false)
    sc = loglog ? :log10 : :identity
    fin = isfinite.(t_switches)
    t_switches  = t_switches[fin]
    mean_tx     = mean_tx[fin];    std_tx     = std_tx[fin]
    mean_t_lyt  = mean_t_lyt[fin]; std_t_lyt  = std_t_lyt[fin]
    mean_t_lyso = mean_t_lyso[fin];std_t_lyso = std_t_lyso[fin]
    p_lyso      = p_lyso[fin]
    if loglog
        keep = t_switches .> 0
        t_switches  = t_switches[keep]
        mean_tx     = mean_tx[keep];    std_tx     = std_tx[keep]
        mean_t_lyt  = mean_t_lyt[keep]; std_t_lyt  = std_t_lyt[keep]
        mean_t_lyso = mean_t_lyso[keep];std_t_lyso = std_t_lyso[keep]
        p_lyso      = p_lyso[keep]
    end
    if loglog
        mean_tx     = nan_nonpositive(mean_tx)
        mean_t_lyt  = nan_nonpositive(mean_t_lyt)
        mean_t_lyso = nan_nonpositive(mean_t_lyso)
        p_lyso      = nan_nonpositive(p_lyso)
    end

    # Plot τ^*(T_2)

    kw = (xlabel=L"T_2\ [\mathrm{min}]", xscale=sc, yscale=sc)

    p2 = scatter(t_switches, mean_t_lyt; ylabel=L"\tau^*_{\mathrm{i}}\ [\mathrm{min}]", color=c_lytic, label=L"p_{\mathrm{lyt}}",  kw...)
    scatter!(p2, t_switches, mean_t_lyso; color=c_lyso, label=L"p_{\mathrm{lyso}}")
    plot!(p2, x->min(x/2+mean_t_lyso[1], t_pred_lyso), label="Prediction", color=c_lyso, alpha=ALPHA_PREDICTION)

    plot!(p2, x-> x<t_pred_lyt ? x/2+sqrt(t_pred_lyt^2/2-x^2/4) : t_pred_lyt, label="Prediction", color=c_lytic, alpha=ALPHA_PREDICTION)

    if !isnothing(t_pred_lyt)
        vline!(p2, [t_pred_lyt],  color=c_lytic, linestyle=LINESTYLE_THRESHOLD, label=L"\tau^*_{\mathrm{lyt}}(\mathrm{MOI}\ 1)")
        hline!(p2, [t_pred_lyt], color=c_lytic, linestyle=LINESTYLE_THRESHOLD)
    end
    if !isnothing(t_pred_lyso)
        vline!(p2, [t_pred_lyso], color=c_lyso,  linestyle=LINESTYLE_THRESHOLD, label=L"\tau^*_{\mathrm{lyso}}(\mathrm{MOI}\ 1)")
        hline!(p2, [t_pred_lyso], color=c_lyso, linestyle=LINESTYLE_THRESHOLD)
    end

    # Plot Prob lysogeny as function of T_2
    p4 = scatter(t_switches, p_lyso; ylims=(0,1), color=:black, ylabel=LABEL_P_LYSO_AXIS, kw...)
    if !isnothing(p_moi2)
        hline!(p4, [p_moi2], color=c_dashed_line, linestyle=LINESTYLE_THRESHOLD,  label=L"P(\mathrm{MOI}\ 2)")
    end
    if !isnothing(p_moi1)
        hline!(p4, [p_moi1], color=c_dashed_line,  linestyle=LINESTYLE_THRESHOLD, label=L"P(\mathrm{MOI}\ 1)")
    end
    if !isnothing(t_pred_lyt)
        vline!(p4, [t_pred_lyt],  color=c_lytic, linestyle=LINESTYLE_THRESHOLD, label=L"\tau^*_{\mathrm{lyt}}(\mathrm{MOI}\ 1)")
    end
    if !isnothing(t_pred_lyso)
        vline!(p4, [t_pred_lyso], color=c_lyso,  linestyle=LINESTYLE_THRESHOLD, label=L"\tau^*_{\mathrm{lyso}}(\mathrm{MOI}\ 1)")
    end
    return p2, p4
end

function main(results_dir="results/vary_T2", plots_dir="plots/vary_T2")
    for (root, stats_files) in find_stats_files(results_dir; prefix="stats_tswitch_")
        for fname in stats_files
            fpath = joinpath(root, fname)
            stem  = splitext(fname)[1]

            t_switches = sorted_group_keys_as_floats(fpath)
            isempty(t_switches) && continue

            _, _, _, _, _, sc0 = load_statistics_tswitch(fpath, first(t_switches))
            param_subdir = param_subdir_name(sc0[:k_txs_pre], sc0[:k_trs])
            deg_subdir   = degradation_subdir(sc0[:k_dms])
            out_dir = joinpath(plots_dir, param_subdir, deg_subdir)
            mkpath(out_dir)

            # scalar statistics vs t_switch
            mean_tx = Float64[];  std_tx     = Float64[]
            mean_t_lyt  = Float64[];  std_t_lyt  = Float64[]
            mean_t_lyso = Float64[];  std_t_lyso = Float64[]
            p_lyso      = Float64[]
            for t_sw in t_switches
                _, _, _, _, _, sc = load_statistics_tswitch(fpath, t_sw)
                push!(mean_tx,    sc[:mean_tx]);     push!(std_tx,     sc[:std_tx])
                push!(mean_t_lyt,  sc[:mean_t_lyt]);  push!(std_t_lyt,  sc[:std_t_lyt])
                push!(mean_t_lyso, sc[:mean_t_lyso]); push!(std_t_lyso, sc[:std_t_lyso])
                push!(p_lyso, sc[:p_lyso])
            end

            p_moi2 = first(t_switches) == 0.0  ? first(p_lyso) : nothing
            p_moi1 = isinf(last(t_switches))   ? last(p_lyso)  : nothing

            t_pred_lyt = mean_t_lyt[end]
            t_pred_lyso = mean_t_lyso[end]

            scalar_args = (t_switches, mean_tx, std_tx, mean_t_lyt, std_t_lyt,
                           mean_t_lyso, std_t_lyso, p_lyso)
            p1, p2 = plot_scalars_tswitch(scalar_args...; t_pred_lyt, t_pred_lyso, p_moi1, p_moi2)
            savefig(p1,joinpath(out_dir, "$(stem)_mfpt.pdf"))
            savefig(p2,joinpath(out_dir, "$(stem)_prob_lysogeny.pdf"))
        end
    end
end

main()
