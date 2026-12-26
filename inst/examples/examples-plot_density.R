
data <- serodynamics::nepal_sees_jags_output

# Specifying isotype and stratification for traceplot.
plot_density(
             data = data,
             iso = "HlyE_IgA",
             strat = "typhi")

# Diagnosing the population-level parameters instead of the predictive
# distribution for a new individual. `plot_density()` returns a list indexed
# by stratum and then antigen-isotype.
density_plots <- plot_density(
                              data = data,
                              iso = "HlyE_IgA",
                              strat = "typhi",
                              param_source = "population")
density_plots[["typhi"]][["HlyE_IgA"]]
