# cESPRIT.jl
A small package for implementing the ESPRIT algorithm[[1-3]](#1), allowing for complex frequencies and amplitudes.

The package fits a function $\chi(t)$ by:
$\begin{equation}\chi(t)\approx\sum_{k=1}^n\kappa_k e^{\lambda_k t}\end{equation}$

## Installation
```
import Pkg; Pkg.add("url=https://github.com/wynter-alford/cESPRIT.jl")
```

## Usage
Fitting a function `c(t)` with 6 modes, using 400 samples:
```
using cESPRIT
c(t) = exp(1im*t-abs(t)/2) + 2exp(-2im*t-3abs(t)/2)
λ,κ = cEsprit(c, 6, 0.2, 10.2, 400)
```

## The ESPRIT Algorithm

1. Choose a time interval $\Delta t$ and cutoff time $t_c=M\Delta t$ to sample the correlation function, where $M\geq n+1$.
2. Let $\chi_j=\chi\big((j-1) \Delta t\big)$ for $j=1,\dots,2M+1$.
3. Choose the parameter $n+1\leq L< M$, let $K=M-L+1$, and construct the $L\times K$ Hankel matrix $\mathbf{H}_{ij}=\chi_{i+j-1}$.
4. Compute the singular value decomposition $H=U\Sigma V$,
    where $U$ is the $L\times L$ matrix of left singular vectors, $V$ is $K\times K$, and $\Sigma$ is the $L\times K$ matrix of singular values.
5. Define $U_s$ to be the $L\times n$ matrix obtained by taking the $n$ columns of $U$ corresponding to the $n$ largest singular values, and construct the matrix $F$ by solving
    $\begin{equation}
        \underline{U_s}F=\overline{U_s}\,,
    \end{equation}$
    where $\underline{U_s}$ ($\overline{U_s}$) is the $(L-1)\times n$ matrix obtained by taking the matrix $U_s$ and removing the bottom (top) row(note that none of these $U_s$ matrices are unitary).
6. Compute the eigenvalues of $F$, denoted $f_k$. These relate to the exponents in~\eqref{eqn:apx-tofit} by:
    $\begin{equation}
        f_k=e^{-\lambda_k\Delta t}\,.
    \end{equation}$
7. Obtain the amplitudes $\kappa_k$ by least-squares fitting the equations 
    $\begin{equation}
    \chi_j=\sum_{k=1}^n \kappa_kf_k^j\,,\quad j=0,1,\dots n\,.
    \end{equation}$


## References
<a id="1">[1]</a> A. Paulraj, R. Roy, and T. Kailath, “A subspace rotation approach to signal parameter estimation,” Proc. IEEE 74, 1044–1046 (1986).

<a id="1">[2]</a> R. Roy, A. Paulraj, and T. Kailath, “ESPRIT–A subspace rotation approach to estimation of parameters of cisoids in noise,” IEEE Trans. Acoust., Speech, Signal Process. 34, 1340–1342 (1986).

<a id="1">[3]</a> Souleymen Sahnoun, Konstantin Usevich, and Pierre Comon, “Multidimensional ESPRIT for Damped and Undamped Signals: Algorithm, Computations, and Perturbation Analysis,” IEEE Trans. Signal Process. 65, 5897–5910 (2017).