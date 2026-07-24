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
    end
end

main()
