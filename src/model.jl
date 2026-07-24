using StatsBase

mutable struct system
    N_species::Int
    Ms::Vector{Int}
    Ps::Vector{Int}
    k_tx::Vector{Float64}
    k_tr::Vector{Float64}
    k_p::Vector{Float64}
    k_dm::Vector{Float64}
    rates::Vector{Float64}
    current_t::Float64
end

# Event layout: 1..N = transcription, N+1..2N = translation,
#               2N+1..3N = proteolysis, 3N+1..4N = mRNA degradation
function update_all_rates!(sys::system)
    sys.rates = vcat(sys.k_tx, sys.k_tr .* sys.Ms, sys.k_p .* sys.Ps, sys.k_dm .* sys.Ms)
end

function update_tr_rate!(sys::system, ind::Int)
    @assert 0 < ind <= sys.N_species "Got $ind when system N_species=$(sys.N_species)"
    sys.rates[sys.N_species + ind] = sys.k_tr[ind] * sys.Ms[ind]
end

function update_pr_rate!(sys::system, ind::Int)
    @assert 0 < ind <= sys.N_species "Got $ind when system N_species=$(sys.N_species)"
    sys.rates[2 * sys.N_species + ind] = sys.k_p[ind] * sys.Ps[ind]
end

function update_dm_rate!(sys::system, ind::Int)
    @assert 0 < ind <= sys.N_species "Got $ind when system N_species=$(sys.N_species)"
    sys.rates[3 * sys.N_species + ind] = sys.k_dm[ind] * sys.Ms[ind]
end

function draw_event(sys::system)
    # Gillespie step: draw waiting time and select next event
    r1, r2 = rand(2)
    sum_rates = sum(sys.rates)
    Δt = log(1 / r1) / sum_rates
    event_id = findfirst(cumsum(sys.rates) .> r2 * sum_rates)
    return Δt, event_id
end

function perform_event!(sys::system, ev_id::Int, Δt::Float64)
    if ev_id <= sys.N_species
        # transcription: produce one mRNA
        sys.Ms[ev_id] += 1
        update_tr_rate!(sys, ev_id)
        update_dm_rate!(sys, ev_id)
    elseif ev_id <= 2 * sys.N_species
        # translation: produce one protein
        ind = ev_id - sys.N_species
        sys.Ps[ind] += 1
        update_pr_rate!(sys, ind)
    elseif ev_id <= 3 * sys.N_species
        # proteolysis: degrade one protein
        ind = ev_id - 2 * sys.N_species
        sys.Ps[ind] -= 1
        update_pr_rate!(sys, ind)
    elseif ev_id <= 4 * sys.N_species
        # mRNA degradation: degrade one mRNA
        ind = ev_id - 3 * sys.N_species
        sys.Ms[ind] -= 1
        update_tr_rate!(sys, ind)
        update_dm_rate!(sys, ind)
    else
        @error "Got ev_id $(ev_id) when N_species is $(sys.N_species)"
    end
    sys.current_t+=Δt
end

function init_simulation(k_txs, k_trs, k_prs; k_dms=nothing)
    @assert length(k_txs) == length(k_trs) "Got different length k_tx and k_tr!"
    @assert length(k_prs) == length(k_txs) "Got different length k_pr!"
    N_species = length(k_txs)
    k_dms = isnothing(k_dms) ? zeros(N_species) : k_dms
    @assert length(k_dms) == N_species "Got different length k_dm!"

    sys = system(N_species, zeros(Int, N_species), zeros(Int, N_species),
                 copy(k_txs), copy(k_trs), copy(k_prs), copy(k_dms), Float64[], 0.0)
    update_all_rates!(sys)
    return sys
end

function run_sim!(sys::system, N_samples, sampling_t)
    last_sample = 0.0
    Ms_out = zeros(Int, sys.N_species, N_samples)
    Ps_out = zeros(Int, sys.N_species, N_samples)
    ts = zeros(N_samples)
    t_index = 1

    while t_index <= N_samples
        Δt, ev_id = draw_event(sys)
        perform_event!(sys, ev_id, Δt)
        last_sample += Δt
        while last_sample > sampling_t && t_index <= N_samples
            ts[t_index] = sys.current_t
            Ms_out[:, t_index] .= sys.Ms
            Ps_out[:, t_index] .= sys.Ps
            last_sample -= sampling_t
            t_index += 1
        end
    end
    return ts, Ps_out, Ms_out
end
