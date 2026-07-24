using Plots
using LaTeXStrings
include("../src/plotting.jl")

setup_plot_theme(size=(580, 400), log_scale=true, minorticks=9)

g_lyso(k_p, k_tr, k_tx, R)= k_p^2/k_tr/k_tx/(R-1+R*sqrt(1-2/R))

#Output paths
plot_dir="plots/Fig_1/"
mkpath(plot_dir)

#Starting concentrations; mostly to avoid log log plot problems
m0 = 0.0001
p0 = 0.0001

MOIs=0.25:0.25:10
Ps = 0.25:0.25:5
Ts = 0.25:0.25:5

p_crit = 35

#Parameters from Yao et al. 2021
Yao_k_tx_lyt = 2.2
Yao_k_tx_lyso = 5.2
Yao_k_m = 0.1
Yao_k_tr_lyso = 0.035 #translation rate roughly 1/6 molecules/s 
Yao_k_tr_lyt = 0.035

#half-life is 1 minute : 1/2 = e^-k 1 min -> k = log(2)
early_deg_rate = log(2)

R = Yao_k_tx_lyso*Yao_k_tr_lyso/Yao_k_tr_lyt/Yao_k_tx_lyt
g_lyso_pred = g_lyso(early_deg_rate, Yao_k_tr_lyso, Yao_k_tx_lyso, R)

#cell volume to get concentration units
V_0=2e-15
conc_units=(6.022e-23)/V_0*1e9 #1 molecule per cell volume in nM

tspan = (0.5, 20.0)

# First, just the amount of protein over time
#Figure 1B
p = plot(ylabel=L"\mathrm{Protein\ concentration\ } [p_{\mathrm{c}}]", xlabel=L"\mathrm{Time\ [min]}", xlims=tspan)
hline!(p, [1], linestyle=:dot, color=c_dashed_line)
#p_lyt; MOI=1 and 2
plot!(p, t-> Yao_k_tr_lyt*Yao_k_tx_lyt*conc_units/p_crit/Yao_k_m*(t-1/Yao_k_m+exp(-Yao_k_m*t)/Yao_k_m), color=c_lytic, label=L"p_{\mathrm{lytic}}(\mathrm{MOI}=1)", alpha=0.5)
plot!(p, t-> 2*Yao_k_tr_lyt*Yao_k_tx_lyt*conc_units/p_crit/Yao_k_m*(t-1/Yao_k_m+exp(-Yao_k_m*t)/Yao_k_m), color=c_lytic, label=L"p_{\mathrm{lytic}}(\mathrm{MOI}=2)")
#p_lyso; MOI=1 and 2
plot!(p, t-> Yao_k_tr_lyso*Yao_k_tx_lyso*conc_units/p_crit/Yao_k_m*(t-1/Yao_k_m+exp(-Yao_k_m*t)/Yao_k_m), color=c_lyso, label=L"p_{\mathrm{lyso}}(\mathrm{MOI}=1)", alpha=0.5)
plot!(p, t-> 2*Yao_k_tr_lyso*Yao_k_tx_lyso*conc_units/p_crit/Yao_k_m*(t-1/Yao_k_m+exp(-Yao_k_m*t)/Yao_k_m), color=c_lyso, label=L"p_{\mathrm{lyso}}(\mathrm{MOI}=2)")
savefig(plot_dir*"null_model_time_traces.pdf")

#without mRNA deg
p = plot(ylabel=L"\mathrm{Protein\ concentration\ } [p_{\mathrm{c}}]", xlabel=L"\mathrm{Time\ [min]}", xlims=tspan)
hline!(p, [1], linestyle=:dot, color=c_dashed_line)
#p_lyt; MOI=1 and 2
plot!(p, t-> Yao_k_tr_lyt*Yao_k_tx_lyt*t^2*conc_units/2/p_crit, color=c_lytic, label=L"p_{\mathrm{lytic}}(\mathrm{MOI}=1)", alpha=0.5)
plot!(p, t-> Yao_k_tr_lyt*Yao_k_tx_lyt*t^2*conc_units*2/2/p_crit, color=c_lytic, label=L"p_{\mathrm{lytic}}(\mathrm{MOI}=2)")
#p_lyso; MOI=1 and 2
plot!(p, t-> Yao_k_tr_lyso*Yao_k_tx_lyso*t^2*conc_units/2/p_crit, color=c_lyso, label=L"p_{\mathrm{lyso}}(\mathrm{MOI}=1)", alpha=0.5)
plot!(p, t-> Yao_k_tr_lyso*Yao_k_tx_lyso*t^2*conc_units*2/2/p_crit, color=c_lyso, label=L"p_{\mathrm{lyso}}(\mathrm{MOI}=2)")
savefig(plot_dir*"null_model_time_traces_no_mRNA_deg.pdf")

#Figure 1C
p = plot(ylabel=L"\mathrm{Protein\ concentration\ } [p_{\mathrm{c}}]", xlabel=L"\mathrm{Time\ [min]}", xlims=tspan)
hline!(p, [1], linestyle=:dot, color=c_dashed_line)
#p_lyt; MOI=1 and 2
plot!(p, t-> Yao_k_tr_lyt*Yao_k_tx_lyt*t^2*conc_units/2/p_crit, color=c_lytic, label=L"p_{\mathrm{lytic}}(\mathrm{MOI}=1)", alpha=0.5)
plot!(p, t-> Yao_k_tr_lyt*Yao_k_tx_lyt*t^2*conc_units*2/2/p_crit, color=c_lytic, label=L"p_{\mathrm{lytic}}(\mathrm{MOI}=2)")
#p_lyso; MOI=1 and 2
plot!(p, t-> (Yao_k_tr_lyso*Yao_k_tx_lyso*conc_units*t/early_deg_rate+ (exp(-early_deg_rate*t)-1)*Yao_k_tr_lyso*Yao_k_tx_lyso*conc_units/early_deg_rate^2)/p_crit, color=c_lyso, label=L"p_{\mathrm{lyso}}(\mathrm{MOI}=1)", alpha=0.5)
plot!(p, t-> (Yao_k_tr_lyso*Yao_k_tx_lyso*2*conc_units*t/early_deg_rate+ (exp(-early_deg_rate*t)-1)*Yao_k_tr_lyso*Yao_k_tx_lyso*2*conc_units/early_deg_rate^2)/p_crit, color=c_lyso, label=L"p_{\mathrm{lyso}}(\mathrm{MOI}=2)")
savefig(plot_dir*"protease_model_time_traces_no_mRNA_deg.pdf")

p = plot(ylabel=L"\mathrm{Protein\ concentration\ } [p_{\mathrm{c}}]", xlabel=L"\mathrm{Time\ [min]}", xlims=tspan)
hline!(p, [1], linestyle=:dot, color=c_dashed_line)
#p_lyt; MOI=1 and 2
        #k_tr*k_tx/k_m * (t - 1. /k_m + exp(-k_m*t)/k_m)
plot!(p, t-> Yao_k_tr_lyt*Yao_k_tx_lyt*conc_units/p_crit/Yao_k_m*(t-1/Yao_k_m+exp(-Yao_k_m*t)/Yao_k_m), color=c_lytic, label=L"p_{\mathrm{lytic}}(\mathrm{MOI}=1)", alpha=0.5)
plot!(p, t-> 2*Yao_k_tr_lyt*Yao_k_tx_lyt*conc_units/p_crit/Yao_k_m*(t-1/Yao_k_m+exp(-Yao_k_m*t)/Yao_k_m), color=c_lytic, label=L"p_{\mathrm{lytic}}(\mathrm{MOI}=2)")
#p_lyso; MOI=1 and 2
plot!(p, t-> Yao_k_tr_lyso*Yao_k_tx_lyso*conc_units/Yao_k_m/p_crit*((1-exp(-early_deg_rate*t))/early_deg_rate+(exp(-Yao_k_m*t)-exp(-early_deg_rate*t))/(Yao_k_m-early_deg_rate)), color=c_lyso, label=L"p_{\mathrm{lyso}}(\mathrm{MOI}=1)", alpha=0.5)
plot!(p, t-> 2*Yao_k_tr_lyso*Yao_k_tx_lyso*conc_units/Yao_k_m/p_crit*((1-exp(-early_deg_rate*t))/early_deg_rate+(exp(-Yao_k_m*t)-exp(-early_deg_rate*t))/(Yao_k_m-early_deg_rate)), color=c_lyso, label=L"p_{\mathrm{lyso}}(\mathrm{MOI}=2)")
savefig(plot_dir*"protease_model_time_traces_mRNA_deg.pdf")

#Figure 1D; critical time as a function of MOI
ts = logrange(0.9, 10^1.25, 500)

gs_lyso = [p_crit*early_deg_rate/(Yao_k_tx_lyso*Yao_k_tr_lyso*conc_units)/(t+(exp(-t*early_deg_rate)-1)/early_deg_rate) for t in ts]
g_lyso_alphas = (gs_lyso.-minimum(gs_lyso))./maximum(gs_lyso.-minimum(gs_lyso))*0.95 .+ 0.05

gs = gs_lyso
g_alphas = (gs.-minimum(gs))./maximum(gs.-minimum(gs))*0.95 .+ 0.05

p_t = plot(xlabel=L_G_PHAGE, ylabel=L"\mathrm{Activation\ time\ }[\mathrm{min}]", xlims=(0.3, 10), ylims=(0.9, 10^1.25), xticks=([0.5,1,2,4,8], [0.5,1,2,4, 8]), yticks=([1, 2, 4, 8, 16], [1,2,4,8,16]))
vline!(p_t, [g_lyso_pred*1.1], linestyle=:dot, color=c_dashed_line, label=L"g_{\mathrm{lyso}}")
plot!(p_t, gs, g-> sqrt(2*p_crit/(g*conc_units*Yao_k_tx_lyt*Yao_k_tr_lyt)), color=c_lytic, label=L"p_{\mathrm{lytic}}(\mathrm{MOI}=1)", alpha=g_alphas)
plot!(p_t, gs_lyso, ts, color=c_lyso, label=L"p_{\mathrm{lyso}}", alpha=g_lyso_alphas)
savefig(plot_dir*"protease_model_critical_times_corrected.pdf")

# Version without mRNA degradation; g_lyso slightly offset
gs = logrange(0.1,8,500)
g_alphas = gs./maximum(gs)*0.95 .+ 0.05
p_t = plot(xlabel=L_G_PHAGE, ylabel=L"\mathrm{Activation\ time\ }[\mathrm{min}]", xlims=(0.1, 8))
vline!(p_t, [p_crit*early_deg_rate^2*(Yao_k_tr_lyt*Yao_k_tx_lyt)/(2*Yao_k_tr_lyso^2*Yao_k_tx_lyso^2*conc_units)], linestyle=:dot, color=c_dashed_line, label=L"g_{\mathrm{lyso}}")
plot!(p_t, gs, g-> sqrt(2*p_crit/(g*conc_units*Yao_k_tx_lyt*Yao_k_tr_lyt)), color=c_lytic, label=L"p_{\mathrm{lytic}}(\mathrm{MOI}=1)", alpha=g_alphas)
plot!(p_t, gs, g-> p_crit*early_deg_rate/(g*conc_units*Yao_k_tx_lyso*Yao_k_tr_lyso), color=c_lyso, label=L"p_{\mathrm{lyso}}", yticks=[1,10],alpha=g_alphas)
savefig(plot_dir*"protease_model_critical_times_simple_gradient.pdf")

#Figure 1E; phase diagram w/ MOI and k_p
ph_d = plot(g-> sqrt(2*g*conc_units*(Yao_k_tr_lyso*Yao_k_tr_lyso)/(p_crit*Yao_k_tx_lyt^2*Yao_k_tr_lyt^2))/early_deg_rate, 
            minorticks=0, scale=:identity, ribbon=(0, 5), fillcolor=c_lytic, 
            xlims=(0,8), color=:black, ylims=(0,5), size=(450,400),
            xlabel=L_G_PHAGE, ylabel=L"\mathrm{Relative\ protease\ rate\ }k_{\mathrm{p}}", linewidth=1)
plot!(ph_d , g-> sqrt(2*g*conc_units*(Yao_k_tr_lyso*Yao_k_tr_lyso)/(p_crit*Yao_k_tx_lyt^2*Yao_k_tr_lyt^2))/early_deg_rate, ribbon=(4,0), fillcolor=c_lyso, linecolor=:black, linewidth=1)
savefig(plot_dir*"protease_model_phase_diagram.pdf")
