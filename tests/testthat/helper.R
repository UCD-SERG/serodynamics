# macOS produces different JAGS MCMC output from Linux and Windows, which
# produce identical results, so only macOS needs a snapshot variant.
# `snapr::darwin_variant()` is the shared implementation of that rule.
darwin_variant <- snapr::darwin_variant
