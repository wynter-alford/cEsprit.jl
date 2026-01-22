# cESPRIT.jl
A small package for implementing the ESPRIT algorithm[1-3], allowing for complex frequencies and amplitudes.

The package fits a function $\chi(t)$ by:
$$\chi(t)\approx\sum_{k=1}^n\kappa_k e^{\lambda_k t}$$
