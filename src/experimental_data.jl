using CSV
using DataFrames

const EXPERIMENTAL_DATA_DIR = joinpath(@__DIR__, "..", "experimental_data")

# Zeng et al. 2010 Fig. 2C: % lysogeny vs MOI for "All cells", "Short cells",
# "Long cells". Columns: series, MOI, pct_lysogeny, sem_pct, hill_fit_pct, resid.
# If `series` is given, returns only those rows.
function load_zeng2010_lysogeny(; series::Union{Nothing,AbstractString}=nothing,
                                  path=joinpath(EXPERIMENTAL_DATA_DIR, "zeng2010_fig2c_lysogeny.csv"))
    df = CSV.read(path, DataFrame)
    isnothing(series) || (df = filter(:series => ==(series), df))
    return df
end

# cII half-life (t50_min) vs % lysogenization across host strains (Kihara et al.).
# alt_panel_t50_min is `missing` where no alternative panel value exists.
function load_cII_halflife_lysogenization(;
        path=joinpath(EXPERIMENTAL_DATA_DIR, "cII_halflife_vs_lysogenization.csv"))
    return CSV.read(path, DataFrame)
end
