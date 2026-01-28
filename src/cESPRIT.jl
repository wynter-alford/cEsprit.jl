#  cEsprit.jl    Copyright (C) 2025    Wynter Alford

#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.

#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.

#  You should have received a copy of the GNU General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.

module cESPRIT

export cEsprit

using LinearAlgebra: svd, eigvals

@doc"""
    cEsprit(χ, n, t0, tf, M)
    Uses the ESPRIT[1] algorithm to decompose the function χ(t) as `n` complex exponentials κ_k*e^{λ_k*t}
    χ(t) is sampled M times over the interval t0 ≤ t ≤ tf.

    [1] Paulraj, A., R. Roy, and T. Kailath. “A Subspace Rotation Approach to Signal Parameter Estimation.” Proceedings of the IEEE 74, no. 7 (1986): 1044–46.
    https://doi.org/10.1109/PROC.1986.13583
"""
function cEsprit(χ::Function,n::Int,t0::Real,tf::Real,M::Int;L::Int=n+1)
    @assert M > L ≥ n+1     "Must have M > L ≥ n+1"
    @assert tf > t0     "Must have tf > t0"

    ts = range(t0,tf; length=M)
    χs = χ.(ts)
    K::Int = M-L+1

    H = [χs[i+j-1] for i=1:L, j=1:K]
    U,Σ,_ = svd(H) # U is LxL, V is KxK, Σ is vector 
    Us = U[:,1:n]

    f = Complex.(eigvals(((Us[1:end-1,:])) \ (Us[2:end,:])))
    λ = log.(f)/Float64(ts.step) # these are the frequencies
    _,f,λ = coSort(abs.(f),f, λ)

    F = [f[k]^(j-1) for j=1:M,k=1:n]
    κ̃ = F \ χs[1:M]
    κ = κ̃.*exp.(-λ.*t0)

    return λ, κ
end

function coSort(sortlist, otherlists...; kws...)
    sortind = sortperm(sortlist; kws...)
    return (sortlist[sortind], (l[sortind] for l in otherlists)...)
end

end # module
