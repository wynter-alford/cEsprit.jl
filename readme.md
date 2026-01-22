# cESPRIT.jl
A small package for implementing the ESPRIT algorithm[1-3], allowing for complex frequencies and amplitudes.

The package fits a function $\chi(t)$ by:
$$\chi(t)\approx\sum_{k=1}^n\kappa_k e^{\lambda_k t}$$



## References
[1] A. Paulraj, R. Roy, and T. Kailath, “A subspace rotation approach to signal parameter estimation,” Proc. IEEE 74, 1044–1046 (1986).
[2] R. Roy, A. Paulraj, and T. Kailath, “ESPRIT–A subspace rotation approach to estimation of parameters of cisoids in noise,” IEEE Trans. Acoust., Speech, Signal Process. 34, 1340–1342 (1986).
[3] Souleymen Sahnoun, Konstantin Usevich, and Pierre Comon, “Multidimensional ESPRIT for Damped and Undamped Signals: Algorithm, Computations, and Perturbation Analysis,” IEEE Trans. Signal Process. 65, 5897–5910 (2017).