using Plots
using LaTeXStrings
include("../src/io.jl")
include("../src/theory.jl")
include("../src/plotting.jl")
include("../src/experimental_data.jl")
using Printf
using Statistics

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

# Master curve P_lyso(x) of one model from its collapsed sweep: median p_lyso in log10-x bins,
# made monotone with a running max. Returns bin centres, values, an interpolant in log x that is
# NaN outside the covered range, and the same kind of interpolant for the standard deviation of
# the p_lyso values in each bin (0 for single-point bins). exclude_kp drops that slice (for
# held-out tests).
function collapse_master_curve(mois, k_p2s, lookup; nbins=25, exclude_kp=nothing)
    kps_used = filter(!=(exclude_kp), k_p2s)
    xs = [collapse_x(lookup[(kp, m)], m, kp) for kp in kps_used for m in mois]
    ps = [lookup[(kp, m)][:p_lyso] for kp in kps_used for m in mois]
    edges = range(log10.(extrema(xs))..., length=nbins + 1)
    bin = clamp.(searchsortedlast.(Ref(edges), log10.(xs)), 1, nbins)
    filled = [b for b in 1:nbins if any(==(b), bin)]
    lx = [(edges[b] + edges[b+1]) / 2 for b in filled]
    P  = accumulate(max, [median(ps[bin .== b]) for b in filled])
    sd = [count(==(b), bin) > 1 ? std(ps[bin .== b]) : 0.0 for b in filled]
    function interp(v, x)
        l = log10(x)
        (l < first(lx) || l > last(lx)) && return NaN
        i = clamp(searchsortedlast(lx, l), 1, length(lx) - 1)
        w = (l - lx[i]) / (lx[i+1] - lx[i])
        return (1 - w) * v[i] + w * v[i+1]
    end
    return 10 .^ lx, P, x -> interp(P, x), x -> interp(sd, x)
end

# x at which the monotone master curve (xs, Ps) reaches P_target, interpolating in log x;
# nothing if P_target is outside the curve's range.
function fit_anchor_x(xs, Ps, P_target; warn=true)
    i = findfirst(>=(P_target), Ps)
    if isnothing(i) || i == 1
        warn && @warn "P = $P_target outside master curve range $(extrema(Ps))"
        return nothing
    end
    w = (P_target - Ps[i-1]) / (Ps[i] - Ps[i-1])
    return 10^((1 - w) * log10(xs[i-1]) + w * log10(xs[i]))
end

# Anchored prediction shared by the Kihara and simulation plots: fit x_a so the master curve passes
# through (kps[i_a], Ps[i_a]); with g_lyso ∝ k_p^2, a point at k_p sits at x = x_a (k_p,a/k_p)^2.
# Returns the base plot (prediction curve ± bin s.d. + anchor ring), the predicted P and s.d. at
# each kps and x_a, or nothing if the anchor P is outside the master curve's range.
# draw_curve=false leaves only the axes and the anchor ring.
function plot_anchored_prediction(master, kps, Ps, i_a; xlims, xticks, title="", draw_curve=true)
    xs_m, Ps_m, P, sd = master
    x_a = fit_anchor_x(xs_m, Ps_m, Ps[i_a])
    isnothing(x_a) && return nothing
    x_of(kp) = x_a * (kps[i_a] / kp)^2

    kp_grid = exp.(range(log.(xlims)..., length=200))
    p = plot(xscale=:log10, xlims=xlims, ylims=(0., 1.), legend=:topright, xticks=xticks,
             xlabel=L"k_{\mathrm{p}}\ \mathrm{[1/min]}", ylabel=LABEL_P_LYSO_AXIS,
             title=title, size=(590, 400))
    # empty anchor ring: GR has no transparent marker fill, so draw a white-filled ring first and
    # let the curve and data be drawn over it
    scatter!(p, [kps[i_a]], [Ps[i_a]]; color=:white, markerstrokecolor=c_lyso,
             markersize=10, markerstrokewidth=2, label="Prediction anchor")
    draw_curve && plot_master_prediction!(p, kp_grid, P.(x_of.(kp_grid)), sd.(x_of.(kp_grid)))
    return p, P.(x_of.(kps)), sd.(x_of.(kps)), x_a
end

const LABEL_MASTER_PRED = "Master curve prediction (± s.d.)"
const LABEL_EQ5_PRED    = "Eq. (5) prediction"
const c_eq5             = palette(:tol_bright)[3]

# Master-curve prediction P with a ± s.d. ribbon (s.d. of the master curve's bin), one legend entry.
plot_master_prediction!(p, kp, P, sd) =
    plot!(p, kp, P; ribbon=(P .- clamp.(P .- sd, 0, 1), clamp.(P .+ sd, 0, 1) .- P),
          fillalpha=0.25, color=c_lyso, label=LABEL_MASTER_PRED)

# Eq. (5) (pred_P_lyso) at MOI g and protease rate kp with the simulation parameters sc;
# NaN where the formula's assertions fail or the result is non-finite.
function P_eq5(sc, g, kp)
    P = try
        pred_P_lyso(g .* sc[:k_txs], sc[:k_trs], sc[:k_dms], kp, sc[:p_crit_scale])
    catch e
        e isa AssertionError || e isa DomainError ? NaN : rethrow()
    end
    return isfinite(P) ? P : NaN
end

# Kihara et al. 1997: lysogenization vs protease rate k_p (= ln2/t50 of cII).
# Filled markers: 30 °C pregrowth, open: 37 °C.
function plot_kihara_prediction(master, kihara; anchor_strain="AK990", title="")
    kps = log(2) ./ kihara.t50_min
    P_meas = kihara.lysogenization_pct ./ 100
    i_a = only(findall(==(anchor_strain), kihara.strain))
    res = plot_anchored_prediction(master, kps, P_meas, i_a; xlims=(0.025, 1),
                                   xticks=([0.03, 0.1, 0.3, 1], ["0.03", "0.1", "0.3", "1"]), title=title)
    isnothing(res) && return nothing
    p, P_pred, sd_pred, x_a = res

    println("  Kihara, anchor $(kihara.genotype[i_a]), x_a = $(@sprintf("%.3g", x_a))")
    for (i, r) in enumerate(eachrow(kihara))
        @printf("    %-28s k_p=%5.3f  P_meas=%.3f  P_pred=%.3f ± %.3f\n", r.genotype, kps[i], P_meas[i],
                P_pred[i], sd_pred[i])
    end

    for (T, fill) in ((30, :black), (37, :white))
        sel = kihara.pregrowth_C .== T
        scatter!(p, kps[sel], P_meas[sel]; color=fill, markerstrokecolor=:black,
                 label="Kihara et al. ($(T) °C)")
    end
    # labels slightly above the point to clear the anchor ring; to its right for 37 °C rows (they
    # sit right of their 30 °C counterparts) and near the left edge
    lab_right(i) = kihara.pregrowth_C[i] == 37 || kps[i] < 0.06
    annotate!(p, [(kps[i] * (lab_right(i) ? 1.06 : 0.95), P_meas[i] + 0.03,
                   text(kihara.genotype[i], 7, lab_right(i) ? :left : :right)) for i in eachindex(kps)])
    return p, x_a
end

# Same procedure applied to the simulations: p_lyso vs k_p at fixed MOI, anchored on the grid k_p
# closest to kp_anchor. pred_j(k_p) is the prediction from the master curve built without slice j
# (masters_loo), with x_a refitted on that curve. The drawn curve (and its ± bin s.d. ribbon) blends
# the two neighbouring slices' held-out predictions in log k_p, so at every simulated k_p it equals
# the prediction made without that slice's data. x_a differs slightly per slice; the median is
# returned (for the file name). Eq. (5) at the simulation parameters sc is drawn for comparison.
function plot_sim_anchored_prediction(master, masters_loo, k_p2s, lookup, sc; MOI=1.0, kp_anchor=KP_DEFAULT,
                                      xlims=(0.15, 6), title="")
    P_sim = [lookup[(kp, MOI)][:p_lyso] for kp in k_p2s]
    i_a = argmin(abs.(k_p2s .- kp_anchor))
    kp_a = k_p2s[i_a]
    res = plot_anchored_prediction(master, k_p2s, P_sim, i_a; xlims=xlims,
                                   xticks=([0.2, 0.5, 1, 2, 5], ["0.2", "0.5", "1", "2", "5"]),
                                   title=title, draw_curve=false)
    isnothing(res) && return nothing
    p = first(res)

    x_as = [fit_anchor_x(masters_loo[kp][1], masters_loo[kp][2], P_sim[i_a]; warn=false) for kp in k_p2s]
    pred(f, j, kp) = isnothing(x_as[j]) ? NaN : masters_loo[k_p2s[j]][f](x_as[j] * (kp_a / kp)^2)
    function held_out(f, kp)
        i = searchsortedlast(k_p2s, kp)
        i == 0 && return pred(f, 1, kp)
        i == length(k_p2s) && return pred(f, i, kp)
        w = log(kp / k_p2s[i]) / log(k_p2s[i+1] / k_p2s[i])
        return (1 - w) * pred(f, i, kp) + w * pred(f, i + 1, kp)
    end

    others = [i for i in eachindex(k_p2s) if i != i_a]
    err = [pred(3, i, k_p2s[i]) - P_sim[i] for i in others]
    x_ok = filter(!isnothing, x_as)
    @printf("  sims MOI=%g, anchor k_p=%.3f (P=%.3f): held-out x_a ∈ [%.3g, %.3g], max |P_pred - P_sim| = %.3f\n",
            MOI, kp_a, P_sim[i_a], extrema(x_ok)..., maximum(abs.(filter(!isnan, err))))
    kp_grid = exp.(range(log.(xlims)..., length=300))
    plot_master_prediction!(p, kp_grid, held_out.(3, kp_grid), held_out.(4, kp_grid))

    kp_eq5 = exp.(range(log.(xlims)..., length=40))
    plot!(p, kp_eq5, P_eq5.(Ref(sc), MOI, kp_eq5); color=c_eq5, label=LABEL_EQ5_PRED)
    Δ = filter(!isnan, [P_eq5(sc, MOI, kp) - P_sim[i] for (i, kp) in enumerate(k_p2s)])
    @printf("    Eq. (5): max |P_Eq5 - P_sim| = %.3f\n", maximum(abs.(Δ)))

    scatter!(p, k_p2s, P_sim; color=:black, label=latexstring("\\mathrm{Simulation,\\ MOI}=$(MOI)"))
    return p, median(x_ok)
end

# Saves plt as <stem>_xa_<x_a>.pdf (x_a to 3 significant digits, for the caption), removing
# files from earlier runs with the same stem but a different x_a.
function save_with_xa(plt, out_dir, stem, x_a)
    foreach(f -> rm(joinpath(out_dir, f)), filter(f -> startswith(f, stem * "_xa_"), readdir(out_dir)))
    savefig(plt, joinpath(out_dir, "$(stem)_xa_$(@sprintf("%.3g", x_a)).pdf"))
end

function main(results_dir="results/vary_MOI_kp", plots_dir="plots/vary_MOI_kp")
    kihara = load_cII_halflife_lysogenization()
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

        println("\n$param_subdir / $deg_subdir")
        master = collapse_master_curve(mois, k_p2s, lookup)
        masters_loo = Dict(kp => collapse_master_curve(mois, k_p2s, lookup; exclude_kp=kp) for kp in k_p2s)

        res_k = plot_kihara_prediction(master, kihara; anchor_strain="AK990")
        isnothing(res_k) || save_with_xa(res_k[1], out_dir, "kihara_prediction_anchor_hflKC", res_k[2])

        res_s = plot_sim_anchored_prediction(master, masters_loo, k_p2s, lookup, sc0; MOI=1.0, kp_anchor=KP_DEFAULT)
        isnothing(res_s) || save_with_xa(res_s[1], out_dir, "sim_prediction_MOI1_anchor_default", res_s[2])
    end
end

main()
