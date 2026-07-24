using Plots
using LaTeXStrings

# Shared GR theme. Small per-script variations (figure size, log-scale axes,
# minor ticks, whether the title uses the same serif font) are exposed as
# keyword arguments; anything else (grid, frame, fonts, linewidth, legend
# position) is common to every figure in the paper.
function setup_plot_theme(; size=(580, 400), log_scale::Bool=false,
                             minorticks=nothing, titlefont::Bool=false)
    kwargs = Dict{Symbol,Any}(
        :grid => false, :framestyle => :box, :label => "",
        :legendfont => (12, "Times New Roman"), :tickfontsize => 12,
        :guidefont => (14, "Times New Roman"), :tickfontfamily => "Times New Roman",
        :colorbar_tickfontsize => 12, :colorbar_titlefontsize => 14,
        :colorbar_titlefontfamily => "Times New Roman",
        :linewidth => 3, :legend => :outerright, :size => size,
    )
    titlefont && (kwargs[:titlefont] = "Times New Roman")
    log_scale && (kwargs[:scale] = :log10)
    minorticks === nothing || (kwargs[:minorticks] = minorticks)
    gr(; kwargs...)
end

# ── Species colors ──────────────────────────────────────────────────────────
const c_lyso        = palette(:tol_bright)[1]
const c_lytic       = palette(:tol_bright)[2]
const c_dashed_line = :gray

# ── Named conventions ───────────────────────────────────────────────────────
const ALPHA_PREDICTION     = 0.2   # theory/mean-field curve overlaid on sim data or scalar trends
const ALPHA_KP0_COMPARISON = 0.35  # dimmed "k_p = 0" series in plot_p_lyso_comparison_kp
const LINESTYLE_THRESHOLD  = :dot  # critical-value reference lines (p*, τ*, P(MOI=1/2))
const LINESTYLE_ASYMPTOTE  = :dash # power-law/asymptotic-scaling overlay lines

# ── Shared axis/legend labels ───────────────────────────────────────────────
const L_G_PHAGE          = L"g_{\mathrm{phage}}\ [1/V_{\mathrm{cell}}]"
const L_M_LYT            = L"m_{\mathrm{lyt}}"
const L_M_LYSO           = L"m_{\mathrm{lyso}}"
const L_P_LYT            = L"p_{\mathrm{lyt}}"
const L_P_LYSO           = L"p_{\mathrm{lyso}}"
const LABEL_P_LYSO_AXIS  = L"\mathrm{Probability\ of\ lysogeny,}\ \mathbb{P}_{\mathrm{lyso}}"
const LABEL_P_LYSO_PLAIN = "Probability of lysogeny"

# Non-positive values become NaN so they drop out of log-scale plots.
nan_nonpositive(x::Real) = x > 0 ? float(x) : NaN
nan_nonpositive(v::AbstractArray) = nan_nonpositive.(v)
