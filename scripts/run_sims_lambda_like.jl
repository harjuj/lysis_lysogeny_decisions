using HDF5
include("../src/model.jl")
include("../src/io.jl")

# Run N_sims Gillespie simulations and return averaged statistics.
# Scalar crossing/threshold times are averaged only over simulations where the
# event actually occurs within max_t. NaN is returned for any statistic with
# no contributing simulations.
function gather_statistics(k_txs, k_trs, k_ps, k_dms, MOI, N_sims, p_crit_scale, max_t, dt_sample;
                           dt_hist=nothing, N_max=500)
    N_samples = floor(Int, max_t / dt_sample)
    N_species = length(k_txs)

    sum_Ms  = zeros(N_species, N_samples)
    sum_Ms2 = zeros(N_species, N_samples)
    sum_Ps  = zeros(N_species, N_samples)
    sum_Ps2 = zeros(N_species, N_samples)

    N_hist_samples = isnothing(dt_hist) ? 0 : floor(Int, max_t / dt_hist)
    hist_ts = isnothing(dt_hist) ? Float64[] : collect(dt_hist:dt_hist:N_hist_samples*dt_hist)
    hist_strides = isnothing(dt_hist) ? Int[] : [min(round(Int, i * dt_hist / dt_sample), N_samples) for i in 1:N_hist_samples]
    hist_Ms_acc = N_hist_samples > 0 ? zeros(Int, N_max, N_species, N_hist_samples) : nothing
    hist_Ps_acc = N_hist_samples > 0 ? zeros(Int, N_max, N_species, N_hist_samples) : nothing

    # t_x: last time at which P2 > P1 (proxy for crossing time)
    sum_tx = 0.0;  sum_tx2 = 0.0;  n_tx = 0

    # p_lyso: fraction of runs where P2 reaches p_crit before P1
    n_lyso = 0
    n_not_neither = 0

    # threshold crossing times (in minutes)
    sum_t_lyt  = 0.0;  sum_t_lyt2  = 0.0;  n_t_lyt  = 0
    sum_t_lyso = 0.0;  sum_t_lyso2 = 0.0;  n_t_lyso = 0

    ts_out = collect(dt_sample:dt_sample:N_samples*dt_sample)
    for _ in 1:N_sims
        sys = init_simulation(k_txs .* MOI, k_trs, k_ps; k_dms=k_dms)
        ts, Ps, Ms = run_sim!(sys, N_samples, dt_sample)

        sum_Ms  .+= Ms
        sum_Ms2 .+= Ms .^ 2
        sum_Ps  .+= Ps
        sum_Ps2 .+= Ps .^ 2

        if N_hist_samples > 0
            for (hi, si) in enumerate(hist_strides)
                for s in 1:N_species
                    m = Ms[s, si] + 1
                    p = Ps[s, si] + 1
                    m <= N_max && (hist_Ms_acc[m, s, hi] += 1)
                    p <= N_max && (hist_Ps_acc[p, s, hi] += 1)
                end
            end
        end

        # last sample where P2 > P1
        tx_idx = findlast(Ps[2, :] .> Ps[1, :])
        if !isnothing(tx_idx)
            t = ts[tx_idx]
            sum_tx += t;  sum_tx2 += t^2;  n_tx += 1
        end

        # first sample where each species crosses p_crit_scale
        lyt_idx  = findfirst(Ps[1, :] .> p_crit_scale[1])
        lyso_idx = findfirst(Ps[2, :] .> p_crit_scale[2])
        t_lyt  = isnothing(lyt_idx)  ? nothing : ts[lyt_idx]
        t_lyso = isnothing(lyso_idx) ? nothing : ts[lyso_idx]

        if !isnothing(t_lyt)
            sum_t_lyt += t_lyt;  sum_t_lyt2 += t_lyt^2;  n_t_lyt += 1
        end
        if !isnothing(t_lyso)
            sum_t_lyso += t_lyso;  sum_t_lyso2 += t_lyso^2;  n_t_lyso += 1
        end

        # count as lyso if P2 reaches threshold first (or P1 never does)
        is_lyso = !isnothing(t_lyso) && (isnothing(t_lyt) || t_lyso < t_lyt)
        n_lyso += is_lyso
        n_not_neither += !(isnothing(t_lyso) && isnothing(t_lyt))
    end

    mean_Ms = sum_Ms  / N_sims
    std_Ms  = sqrt.(max.(sum_Ms2  / N_sims .- mean_Ms .^ 2, 0.0))
    mean_Ps = sum_Ps  / N_sims
    std_Ps  = sqrt.(max.(sum_Ps2  / N_sims .- mean_Ps .^ 2, 0.0))

    _mean_std(s, s2, n) = n > 0 ? (s/n, sqrt(max(s2/n - (s/n)^2, 0.0))) : (NaN, NaN)

    mean_tx,     std_tx     = _mean_std(sum_tx,     sum_tx2,     n_tx)
    mean_t_lyt,  std_t_lyt  = _mean_std(sum_t_lyt,  sum_t_lyt2,  n_t_lyt)
    mean_t_lyso, std_t_lyso = _mean_std(sum_t_lyso, sum_t_lyso2, n_t_lyso)

    _trunc_hist(acc) = begin
        h = float(acc) ./ N_sims
        last_nz = findlast(vec(any(h .!= 0.0, dims=(2, 3))))
        isnothing(last_nz) ? h[1:1, :, :] : h[1:last_nz, :, :]
    end
    hist_Ms = N_hist_samples > 0 ? _trunc_hist(hist_Ms_acc) : zeros(Float64, 0, N_species, 0)
    hist_Ps = N_hist_samples > 0 ? _trunc_hist(hist_Ps_acc) : zeros(Float64, 0, N_species, 0)

    p_lyso = n_lyso / max(n_not_neither, 1)
    return (
        ts          = ts_out,
        mean_Ms     = mean_Ms,    std_Ms     = std_Ms,
        mean_Ps     = mean_Ps,    std_Ps     = std_Ps,
        mean_tx     = mean_tx,    std_tx     = std_tx,
        p_lyso      = p_lyso,
        mean_t_lyt  = mean_t_lyt,  std_t_lyt  = std_t_lyt,
        mean_t_lyso = mean_t_lyso, std_t_lyso = std_t_lyso,
        N_sims      = N_sims,
        hist_ts     = hist_ts,
        hist_Ms     = hist_Ms,
        hist_Ps     = hist_Ps,
    )
end

function main(out_dir="results/vary_MOI")
    # Lambda-like simulation with parameters from Yao et al. 2021.
    # p_crit_scale converts concentration units to molecule counts (p_crit = 1 in scaled units).
    for scale in [25, 50, 100]
        for ktr_ratio in [0.5, 1.0, 2.0]
            p_crit_scale = [scale, scale*ktr_ratio]
            mois   = [0.5, 1, 1.5, 2, 3, 4, 5, 6, 7, 8]
            N_sims = 5000

            k_txs = [2.2, 5.2]                     # transcription rates [/min] at MOI=1
            k_ps  = [0.0, 0]#log(2)] #proteolysis rates [/min/protein]

            max_t     = 8.0        # minutes
            dt_sample = 1.0 / 60.0 # 1 second, converted to minutes
            dt_hist   = 1.0        # histogram snapshot interval [min]
            N_max     = 500        # maximum count bin for histograms

            k_trs = [0.035, 0.035] .* p_crit_scale  # translation rates [/min/mRNA]
            for k_dms in ([0.0, 0.0], [0.1, 0.1])
                for MOI in mois
                    println("Running MOI=$MOI, k_dms=$k_dms, ktr_ratio=$ktr_ratio ...")
                    stats = gather_statistics(k_txs, k_trs, k_ps, k_dms, MOI, N_sims, p_crit_scale, max_t, dt_sample;
                                              dt_hist=dt_hist, N_max=N_max)
                    save_statistics(out_dir, k_txs, k_trs, k_ps, k_dms, MOI, p_crit_scale, stats)
                end
            end
        end
    end
end

main()
