# printing an sr_model shows that header

    Code
      print(nepal_sees_jags_output, n = 3)
    Output
      # An sr_model:      70,000 x 7
      # Posterior draws:  2 chains, 500 retained draws per chain, 199 iterations
      #   discarded (adaptation and burn-in), thinned by 2
      # Parameters:       5 (alpha, shape, t1, y0, y1)
      # Antigen-isotypes: 2 (HlyE_IgA, HlyE_IgG)
      # Subjects:         6 (sees_npl_1, sees_npl_2, sees_npl_128, sees_npl_131,
      #   sees_npl_133, and 1 more)
      # Strata:           bldculres: 2 (typhi, paratyphi)
      # Decay:            power
      # Also attached:    population_params, original_data, priors
        Iteration Chain Parameter Iso_type Stratification Subject      value
            <int> <int> <chr>     <chr>    <chr>          <chr>        <dbl>
      1         1     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00757
      2         2     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00794
      3         3     1 alpha     HlyE_IgA typhi          sees_npl_1 0.00794
      # i 69,997 more rows

