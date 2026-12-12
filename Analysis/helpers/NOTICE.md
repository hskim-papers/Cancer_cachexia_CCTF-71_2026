# Sampler attribution

`initial_gibbs.cpp` translates the gene-specific Gibbs sampler `sample.Z.theta_n` from BayesPrism by Tinyi Chu and the Danko Lab. It retains R random-number functions and is licensed GPL-3.0-or-later; the license is included here. BayesPrism 2.2.3 is installed separately from https://github.com/Danko-Lab/BayesPrism (commit 19052052a6f30833b27e2148294459b0ba2f923e). The helper is used at both inference stages despite its historical filename. The R script verifies agreement with the official sampler before use.
