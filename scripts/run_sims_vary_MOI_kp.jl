using HDF5
using Base.Threads
include("../src/model.jl")
include("../src/io.jl")

function gather_statistics(k_txs, k_trs, k_ps, k_dms, MOI, N_sims, p_crit_scale, max_t, dt_sample)
    N_samples = floor(Int, max_t / dt_sample)
    N_species = length(k_txs)

    sum_Ms  = zeros(N_species, N_samples)
    sum_Ms2 = zeros(N_species, N_samples)
    sum_Ps  = zeros(N_species, N_samples)
    sum_Ps2 = zeros(N_species, N_samples)

    sum_tx = 0.0;  sum_tx2 = 0.0;  n_tx = 0
    n_lyso = 0
    n_not_neither = 0
    sum_t_lyt  = 0.0;  sum_t_lyt2  = 0.0;  n_t_lyt  = 0
    sum_t_lyso = 0.0;  sum_t_lyso2 = 0.0;  n_t_lyso = 0

    ts_out = collect(dt_sample:dt_sample:N_samples*dt_sample)
    for _ in 1:N_sims
        sys = init_simulation(k_txs .* MOI, k_trs, k_ps; k_dms=k_dms)
        ts, Ps, Ms = run_sim!(sys, N_samples, dt_sample)

        sum_Ms  .+= Ms;  sum_Ms2 .+= Ms .^ 2
        sum_Ps  .+= Ps;  sum_Ps2 .+= Ps .^ 2

        tx_idx = findlast(Ps[2, :] .> Ps[1, :])
        if !isnothing(tx_idx)
            t = ts[tx_idx]
            sum_tx += t;  sum_tx2 += t^2;  n_tx += 1
        end

        lyt_idx  = findfirst(Ps[1, :] .> p_crit_scale[1])
        lyso_idx = findfirst(Ps[2, :] .> p_crit_scale[2])
        t_lyt  = isnothing(lyt_idx)  ? nothing : ts[lyt_idx]
        t_lyso = isnothing(lyso_idx) ? nothing : ts[lyso_idx]

        if !isnothing(t_lyt);  sum_t_lyt  += t_lyt;  sum_t_lyt2  += t_lyt^2;  n_t_lyt  += 1; end
        if !isnothing(t_lyso); sum_t_lyso += t_lyso; sum_t_lyso2 += t_lyso^2; n_t_lyso += 1; end

        is_lyso = !isnothing(t_lyso) && (isnothing(t_lyt) || t_lyso < t_lyt)
        n_lyso += is_lyso
        n_not_neither += !(isnothing(t_lyso) && isnothing(t_lyt))
    end

    mean_Ms = sum_Ms / N_sims
    std_Ms  = sqrt.(max.(sum_Ms2 / N_sims .- mean_Ms .^ 2, 0.0))
    mean_Ps = sum_Ps / N_sims
    std_Ps  = sqrt.(max.(sum_Ps2 / N_sims .- mean_Ps .^ 2, 0.0))

    _mean_std(s, s2, n) = n > 0 ? (s/n, sqrt(max(s2/n - (s/n)^2, 0.0))) : (NaN, NaN)
    mean_tx,     std_tx     = _mean_std(sum_tx,     sum_tx2,     n_tx)
    mean_t_lyt,  std_t_lyt  = _mean_std(sum_t_lyt,  sum_t_lyt2,  n_t_lyt)
    mean_t_lyso, std_t_lyso = _mean_std(sum_t_lyso, sum_t_lyso2, n_t_lyso)

    p_lyso = n_lyso / max(n_not_neither, 1)

    return (
        ts = ts_out,
        mean_Ms = mean_Ms,  std_Ms = std_Ms,
        mean_Ps = mean_Ps,  std_Ps = std_Ps,
        mean_tx = mean_tx,  std_tx = std_tx,
        p_lyso      = p_lyso,
        mean_t_lyt  = mean_t_lyt,  std_t_lyt  = std_t_lyt,
        mean_t_lyso = mean_t_lyso, std_t_lyso = std_t_lyso,
        N_sims   = N_sims,
        hist_ts  = Float64[],
        hist_Ms  = zeros(Float64, 0, N_species, 0),
        hist_Ps  = zeros(Float64, 0, N_species, 0),
    )
end

function main(out_dir="results/vary_MOI_kp")
   for scale in [25, 50, 100]
        Threads.@threads for ktr_ratio in [0.5, 1.0, 2.0]
            p_crit_scale = [scale, scale*ktr_ratio]
            mois      = collect(0.5:0.25:8) 
            k_p2_vals = log(2)/4:0.25:5
            N_sims    = 1000

            k_txs = [2.2, 5.2]

            max_t     = 10.0
            dt_sample = 1.0 / 60.0

            fmt(x) = @sprintf("%.4g", x)

            k_trs = [0.035, 0.035] .* p_crit_scale
            param_subdir = "ktx_$(join(fmt.(k_txs), "_"))_ktr_$(join(fmt.(k_trs), "_"))"

            for k_dms in ([0.0, 0.0], [0.1, 0.1])
                for k_p2 in k_p2_vals
                    k_ps = [0.0, k_p2]
                    for MOI in mois
                        println("Running MOI=$MOI, k_p2=$(round(k_p2, digits=3)), k_dms=$k_dms, ktr_ratio=$ktr_ratio ...")
                        stats = gather_statistics(k_txs, k_trs, k_ps, k_dms, MOI, N_sims, p_crit_scale, max_t, dt_sample)
                        save_statistics(joinpath(out_dir, param_subdir), k_txs, k_trs, k_ps, k_dms, MOI, p_crit_scale, stats)
                    end
                end
            end
        end
    end
end

main()
