using Plots
using LaTeXStrings
include("../src/io.jl")
include("../src/theory.jl")
include("../src/plotting.jl")

setup_plot_theme(size=(580, 400))

function load_sweep(root, files)
    all_data = Tuple{Float64, Float64, Dict}[]
    for fname in files
        fpath = joinpath(root, fname)
        mois = sorted_group_keys_as_floats(fpath)
        for MOI in mois
            _, _, _, _, _, sc = load_statistics(fpath, MOI)
            push!(all_data, (sc[:k_ps][2], MOI, sc))
        end
    end
    mois  = sort(unique(d[2] for d in all_data))
    k_p2s = sort(unique(d[1] for d in all_data))
    lookup = Dict((d[1], d[2]) => d[3] for d in all_data)
    return mois, k_p2s, lookup
end

# Phase diagram: probability of lysogenization
function plot_phase_plyso(mois, k_p2s, lookup)
    z = [lookup[(kp, m)][:p_lyso] for kp in k_p2s, m in mois]
    heatmap(mois, k_p2s, z; xticks=0:1:8,
            xlabel=L_G_PHAGE, ylabel=L"k_{\mathrm{p}}\ \mathrm{[1/min]}",
            color=cgrad([c_lytic, :white, c_lyso]), clims=(0, 1), size=(480,400),
            xlims=extrema(mois), ylims=extrema(k_p2s), colorbarticks=0:0.2:1.0,
            colorbar_title=LABEL_P_LYSO_PLAIN)
    plot!(x->sqrt(x)*log(2), color=c_dashed_line)
end

const KP_DEFAULT = log(2)  # default protease rate (cII half-life 1 min)

# Collapse variable x = g_phage/g_lyso(k_p) for MOI m at protease rate kp, with g_lyso from the
# analytical threshold (g_lyso in src/theory.jl) at the simulation parameters sc.
collapse_x(sc, m, kp) = m / g_lyso(kp, sc[:k_txs], sc[:k_trs], sc[:p_crit_scale])

# Curve collapse: p_lyso for every (k_p, MOI) in the sweep against x = g_phage/g_lyso(k_p).
# Since g_lyso ∝ k_p^2, all points should fall on the default-k_p curve; Eq. (5) at the default
# k_p is shown for MOIs in mois_valid (where it was checked against sims). The vertical line marks
# the default k_p at MOI 1.
function plot_plyso_collapse(mois, k_p2s, lookup; mois_valid=(0.5, 8.0))
    pts = [(collapse_x(lookup[(kp, m)], m, kp), lookup[(kp, m)][:p_lyso], kp) for kp in k_p2s for m in mois]
    xs, ps, kps = first.(pts), getindex.(pts, 2), last.(pts)

    sc = lookup[(first(k_p2s), first(mois))]
    gs = exp.(range(log.(mois_valid)..., length=100))
    pred = [pred_P_lyso(g .* sc[:k_txs], sc[:k_trs], sc[:k_dms], KP_DEFAULT, sc[:p_crit_scale]) for g in gs]

    p = plot(xscale=:log10, xlims=(1e-2, 1e3), ylims=(0., 1.), legend=:bottomright,
             xlabel=L"g_{\mathrm{phage}}/g_{\mathrm{lyso}}", ylabel=LABEL_P_LYSO_AXIS, colorbar=false)
    vline!(p, [collapse_x(sc, 1.0, KP_DEFAULT)]; color=c_dashed_line, linestyle=LINESTYLE_THRESHOLD,
           linewidth=2, label=L"\mathrm{Default,\ MOI}=1")
    scatter!(p, xs, ps; marker_z=kps, color=cgrad(:viridis), markersize=3, markerstrokewidth=0,
             label="Simulation")
    plot!(p, collapse_x.(Ref(sc), gs, KP_DEFAULT), pred; color=c_lyso, label="Eq. (5), default")
    # colorbar as its own thin panel: GR ignores tick settings on a marker_z colorbar, and its
    # default ticks collide with the title
    zs = range(extrema(kps)..., length=200)
    cb = heatmap([0, 1], zs, repeat(collect(zs), 1, 2); color=cgrad(:viridis), colorbar=false,
                 xticks=false, ymirror=true, yticks=1:floor(Int, last(zs)),
                 ylabel=L"k_{\mathrm{p}}\ \mathrm{[1/min]}")
    return plot(p, cb; layout=grid(1, 2, widths=[0.94, 0.06]), size=(560, 400), bottom_margin=3Plots.mm)
end

function main(results_dir="results/vary_MOI_kp", plots_dir="plots/vary_MOI_kp")
    for (root, stats_files) in find_stats_files(results_dir)
        mois, k_p2s, lookup = load_sweep(root, stats_files)

        sc0 = lookup[(first(k_p2s), first(mois))]
        param_subdir = param_subdir_name(sc0[:k_txs], sc0[:k_trs])
        deg_subdir   = degradation_subdir(sc0[:k_dms])
        out_dir = joinpath(plots_dir, param_subdir, deg_subdir)
        mkpath(out_dir)

        plt_plyso = plot_phase_plyso(mois, k_p2s, lookup)
        savefig(plt_plyso, joinpath(out_dir, "phase_plyso.pdf"))
        savefig(plot_plyso_collapse(mois, k_p2s, lookup), joinpath(out_dir, "collapse_plyso.pdf"))
    end
end

main()
