using StatsBase
using SpecialFunctions
using QuadGK

function pred_mean_m(t, k_tx, k_m)
    if iszero(k_m)
        return k_tx*t
    else
        return k_tx*(1-exp(-k_m*t))/k_m
    end
end

function pred_mean_p(t, k_tr, k_tx, k_m, k_p)
    if iszero(k_m) && iszero(k_p)
        return k_tr*k_tx*t^2/2
    elseif iszero(k_m)
        return k_tr*k_tx/k_p * (t - 1. / k_p + exp(-k_p*t)/k_p)
    elseif iszero(k_p)
        return k_tr*k_tx/k_m * (t - 1. /k_m + exp(-k_m*t)/k_m)
    else
        return (k_tr*k_tx)/k_m*((1-exp(-k_p*t))/k_p + (exp(-k_m*t)-exp(-k_p*t))/(k_m-k_p))
    end
end

pred_std_m(t, k_tx, k_m) = sqrt(pred_mean_m(t, k_tx, k_m))

# k_m gives negligible correction to std; ignored here
function pred_std_p(t, k_tr, k_tx, k_m, k_p)
    if k_p <= 0
        return sqrt(k_tr*k_tx*t^2*(k_tr*t/3+1/2))
    else
        mean = k_tx*k_tr/k_p^2 * (k_p*t - 1+exp(-k_p*t))
        second_der = k_tx*k_tr^2/k_p^3 * (k_p*t-3/2 +2*exp(-k_p*t)-exp(-2*k_p*t)/2)
        return sqrt(mean+second_der)
    end
end

function pred_t_crit(p_crit, k_tr, k_tx, k_p, k_m)
    if iszero(k_p) || sqrt(p_crit/k_tr/k_tx) < 1/k_p
        #quadratic relationship; sqrt<t^2> ≠ <t>
        return first(quadgk(t-> t * pdf_t_crit_lyt(t, p_crit, k_tr, k_tx, k_m), 0, 50))
    else
        #for linear relationship, we have <p>=p^*=k_tr k_tx <t>/k_p
        return p_crit*k_p/k_tr/k_tx + 1/k_p
    end
end

# For the pdf, we need derivatives
# σ^2 = k_tr k_tx (k_tr t^3/3 + t^2/2) (k_m ignored, as in pred_std_p)
der_sigma_lyt(t, k_tr, k_tx, k_m) = k_tr*k_tx*(k_tr*t^2 + t)/(2*pred_std_p(t, k_tr, k_tx, k_m, 0))

# d<p>/dt = k_tr <m> when k_p=0
der_mu_lyt(t, k_tr, k_tx, k_m) = k_tr*pred_mean_m(t, k_tx, k_m)

function clump_size(t, k_tx, k_tr, k_p, k_m, p_crit)
    m_mean = pred_mean_m(t, k_tx, k_m)
    p_mean = pred_mean_p(t, k_tr, k_tx, k_m, k_p)
    p_std = pred_std_p(t, k_tr, k_tx, k_m, k_p)
    m_cond_mean = m_mean + p_mean / p_std^2 * (p_crit-1-p_mean)
    r_up = k_tr*m_cond_mean
    r_down = k_p*p_crit
    return max(r_up, r_down)/abs(r_up-r_down)
end

#when there's no protease, FPT distribution can be
#directly found from protein distribution
function pdf_t_crit_lyt(t, p_crit, k_tr, k_tx, k_m=0)
    μ = pred_mean_p(t, k_tr, k_tx, k_m, 0)
    σ = pred_std_p(t, k_tr, k_tx, k_m, 0)
    dμ_dt = der_mu_lyt(t, k_tr, k_tx, k_m)
    dσ_dt = der_sigma_lyt(t, k_tr, k_tx, k_m)
    exp_factor = 1/sqrt(2*pi)*exp(-(p_crit-μ)^2/2/σ^2)

    return exp_factor*((p_crit-μ)*dσ_dt/σ^2 + dμ_dt/σ)
end

function bivariate_gaussian_pdf(x, y, μ_x, μ_y, σ_x, σ_y, cov_xy)
    ρ = clamp(cov_xy / (σ_x * σ_y), -0.9999, 0.9999)
    z = (x - μ_x)^2/σ_x^2 - 2*ρ*(x - μ_x)*(y - μ_y)/(σ_x*σ_y) + (y - μ_y)^2/σ_y^2
    return exp(-z / (2*(1 - ρ^2))) / (2π * σ_x * σ_y * sqrt(1 - ρ^2))
end

function gaussian_pdf(x, μ, σ)
    if iszero(σ)
        return 0.
    else
        return exp(-(x-μ)^2/2/σ^2)/sqrt(2*pi)/σ
    end
end

function pred_P_lyso(k_txs, k_trs, k_ms, k_p, p_crits)
    #Helper functions: given rates, define means and stds
    σ_1(t)=pred_std_p(t, k_trs[1], k_txs[1], k_ms[1], 0)
    μ_1(t)=pred_mean_p(t, k_trs[1], k_txs[1], k_ms[1], 0)

    σ_2(t) = pred_std_p(t, k_trs[2], k_txs[2], k_ms[2], k_p)
    μ_2(t) = pred_mean_p(t, k_trs[2], k_txs[2], k_ms[2], k_p)
    
    P_t_lyt_at(t) = pdf_t_crit_lyt(t, p_crits[1], k_trs[1], k_txs[1], k_ms[1])

    if k_p>0
        #Rice formula: average rate of crossing p* at time t
        # k^tr * <m | p=p^*-1> P(p(t)=p*-1)
        # Use <m|p*>=<m> + cov(m,p)/var(p)*(p*-<p>)
        # and for us cov(m,p)=<p>
        function ν(t)
            m_mean = pred_mean_m(t, k_txs[2], k_ms[2])
            p_mean = μ_2(t)
            p_std = σ_2(t)
            m_cond_mean = m_mean + p_mean / p_std^2 * (p_crits[2]-1-p_mean)
            rate=(k_trs[2] * m_cond_mean) * gaussian_pdf(p_crits[2]-1, p_mean, p_std)

            @assert rate>=0 "got rate=$rate"
            return rate
        end

        #cluster size; how many times do you expect to go back and forth across threshold?
        function c(t)
            m_mean = pred_mean_m(t, k_txs[2], k_ms[2])
            p_mean = μ_2(t)
            p_std = σ_2(t)
            m_cond_mean = m_mean + p_mean / p_std^2 * (p_crits[2]-1-p_mean)
            r_up = k_trs[2]*m_cond_mean
            r_down = k_p*p_crits[2]
            @assert r_up>= 0 "got r_up=$r_up"
            @assert r_down>= 0 "got r_down=$r_down"
            return max(r_up, r_down)/abs(r_up-r_down)
        end

        #time integral of ν/ gives expected number of crossing clumps until t
        #this is probability
        # clamp at 0: the expected number of clumps can exceed 1 at high MOI
        P_t_lyso_above(t) = max(0., 1. - first(quadgk(x->ν(x)/c(t), 0.001, t))) #no crossings until t
        # lower bound = 0 might give issues because stds are zero
        # for upper bound, we expect that pretty soon P_t_lyt_below is zero
        integral, err = quadgk(t->P_t_lyso_above(t)*P_t_lyt_at(t), 0.001, 20.0)
        return 1. - integral
    else
        #if there's no protease activity, probability of t_lyso being above t is just probability of p_lyso(t)<p^*
        P_t_lyso_above_no_deg(t) = erfc((μ_2(t)-p_crits[2])/(sqrt(2)*σ_2(t))) / 2.
        integral, err = quadgk(t->P_t_lyso_above_no_deg(t)*P_t_lyt_at(t), 0.001, 20.0)
        return 1. - integral
    end
end

# Analytical lysogeny threshold MOI g_lyso(k_p): smallest MOI at which the lysogenic protein
# (late-time mean g k_tx k_tr (t/k_p - 1/k_p^2)) reaches p*_lyso before the lytic protein
# (mean g k_tx k_tr t^2/2) reaches p*_lyt. With a_i = k_tx,i k_tr,i / p*_i and R = a_lyso/a_lyt,
# g_lyso = k_p^2 / (a_lyso (R - 1 + R sqrt(1 - 2/R))); requires R >= 2. Index 1 = lytic, 2 = lysogenic.
# Same as g_lyso in scripts/plots_fig_1.jl, where k_tr is given in units of p*.
function g_lyso(k_p, k_txs, k_trs, p_crits)
    a = k_txs .* k_trs ./ p_crits
    R = a[2] / a[1]
    @assert R >= 2 "g_lyso needs R >= 2, got R=$R"
    return k_p^2 / (a[2] * (R - 1 + R * sqrt(1 - 2 / R)))
end
