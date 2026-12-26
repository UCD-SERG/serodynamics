
data <- serodynamics::nepal_sees_jags_output

plot_rhat(data = data,
          iso = "HlyE_IgA",
          strat = "typhi")

# Diagnosing the population-level parameters instead of the predictive
# distribution for a new individual.
plot_rhat(data = data,
          iso = "HlyE_IgA",
          strat = "typhi",
          param_source = "population")
