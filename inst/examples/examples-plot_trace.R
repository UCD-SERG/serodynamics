
data <- serodynamics::nepal_sees_jags_output

# Specifying isotype, parameter, and stratification for traceplot.
plot_trace(
           data = data,
           iso = "HlyE_IgA",
           strat = "typhi")

# Diagnosing the population-level parameters instead of the predictive
# distribution for a new individual.
plot_trace(
           data = data,
           iso = "HlyE_IgA",
           strat = "typhi",
           param_source = "population")
