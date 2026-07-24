using Plots
using Random
using LaTeXStrings
include("../src/model.jl")
include("../src/theory.jl")
include("../src/plotting.jl")

setup_plot_theme(size=(500, 400), log_scale=true, minorticks=9, titlefont=true)

# Same parameters as scripts/run_sims_lambda_like.jl (scale=50, ktr_ratio=1.0, no degradation)
k_txs = [2.2, 5.2]                      # transcription rates [/min] at MOI=1
k_ps  = [0.0, log(2)]                      # proteolysis rates [/min/protein]
k_dms = [0.1, 0.1]                      # mRNA degradation rates [/min]
p_crit_scale = [50.0, 50.0]
k_trs = [0.035, 0.035] .* p_crit_scale  # translation rates [/min/mRNA]

max_t     = 8.0        # minutes
dt_sample = 1.0 / 60.0 # 1 second, converted to minutes
N_samples = floor(Int, max_t / dt_sample)

mois = [1, 2, 3]
seeds = [81, 82, 83, 84, 85]

out_dir = "plots/individual_trajectories"
mkpath(out_dir)

for (i, MOI) in enumerate(mois), seed in seeds
    Random.seed!(seed)
    sys = init_simulation(k_txs .* MOI, k_trs, k_ps; k_dms=k_dms)
    ts, Ps, Ms = run_sim!(sys, N_samples, dt_sample)

    P_lyt = Ps[1,:]./p_crit_scale[1]
    P_lyso = Ps[2,:]./p_crit_scale[2]

    ts = nan_nonpositive(ts)
    P_lyso = nan_nonpositive(P_lyso)
    P_lyt = nan_nonpositive(P_lyt)

    p_m = plot(ts, Ms[1, :]; scale=:identity, color=c_lytic,
               label=L_M_LYT, minorticks=0, xlims=(0.3,10),
               xlabel="Time [min]", ylabel="mRNA count")
    plot!(p_m, ts[2:end], pred_mean_m.(ts[2:end], MOI * k_txs[1], k_dms[1]);  color=c_lytic, label="Mean", alpha=ALPHA_PREDICTION)
    plot!(p_m, ts, Ms[2, :]; color=c_lyso, label=L_M_LYSO)
    plot!(p_m, ts[2:end], pred_mean_m.(ts[2:end], MOI * k_txs[2], k_dms[2]); color=c_lyso,  label="Mean", alpha=ALPHA_PREDICTION)
    savefig(p_m, joinpath(out_dir, "mRNA_MOI$(MOI)_seed$(seed).pdf"))

    p_p = plot(ts, P_lyt; color=c_lytic, ylims=(10^-2, 10), xlims=(0.3,10),
               label=L_P_LYT, xlabel="Time [min]",
               ylabel=L"p_{\mathrm{i}}/p^*_{\mathrm{i}}")
    plot!(p_p, ts[2:end], pred_mean_p.(ts[2:end], k_trs[1], MOI * k_txs[1], k_dms[1], k_ps[1]) ./ p_crit_scale[1];
          color=c_lytic, label="Mean", alpha=ALPHA_PREDICTION)
    plot!(p_p, ts, P_lyso; color=c_lyso, label=L_P_LYSO)
    plot!(p_p, ts[2:end], pred_mean_p.(ts[2:end], k_trs[2], MOI * k_txs[2], k_dms[2], k_ps[2]) ./ p_crit_scale[2];
          color=c_lyso, label="Mean", alpha=ALPHA_PREDICTION)
    hline!([1], color=c_dashed_line, alpha=0.5, linestyle=LINESTYLE_THRESHOLD, label=L"p_{\mathrm{i}}=p^*_{\mathrm{i}}")
    savefig(p_p, joinpath(out_dir, "protein_MOI$(MOI)_seed$(seed).pdf"))

    #Zoomed in version to illustrate clumping
    t_idx_max= max(findfirst(P_lyt.>1), findfirst(P_lyso.>1))
    t_idx_min= min(findfirst(P_lyt.>1), findfirst(P_lyso.>1))
    t_min=ts[t_idx_min]-0.3
    t_max=ts[t_idx_max]+0.3
    p_p = plot(ts, P_lyt; color=c_lytic, ylims=(0.8, 1.2), xlims=(t_min, t_max),
               label=L_P_LYT, xlabel="Time [min]", scale=:identity,
               ylabel=L"p_{\mathrm{i}}/p^*_{\mathrm{i}}", minorticks=0)
    plot!(p_p, ts, P_lyso; color=c_lyso, label=L_P_LYSO)
    hline!([1], color=c_dashed_line, alpha=0.5, linestyle=LINESTYLE_THRESHOLD, label=L"p_{\mathrm{i}}=p^*_{\mathrm{i}}")
    savefig(p_p, joinpath(out_dir, "protein_zoomed_in_MOI$(MOI)_seed$(seed).pdf"))
end
