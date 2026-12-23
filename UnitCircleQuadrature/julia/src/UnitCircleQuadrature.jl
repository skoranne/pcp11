"""
    UnitCircleQuadrature

Szegő and rational Szegő quadrature on the unit circle T, from eigenproblems.

References
* [B94] Bultheel, Hendriksen, González-Vera, Njåstad, "Quadrature formulas on the
  unit circle based on rational functions", JCAM 50 (1994) 159–170.
* [S15] Bultheel, Cantero, Cruz-Barroso, "Matrix methods for quadrature formulas on
  the unit circle. A survey", JCAM 284 (2015) 78–100.

Conventions ([S15])
* μ is a probability measure on T; I_μ(f) = ∫ f(e^{it}) dμ(t).
* δ = (δ₁, δ₂, …) are the (rational) Schur/Verblunsky parameters, |δₖ| < 1,
  ηₖ = √(1-|δₖ|²), δ₀ := 1.  An n-point rule uses δ₁…δ_{n-1}; δₙ is replaced by
  a free unimodular u.  Every u ∈ T gives a valid rule.
* Rational case: poles α₁, α₂, … in D (α₀ := 0).  The n-point rule is exact on
  L_{-(n-1),n-1}: rational functions with poles in {αₖ} ∪ {1/ᾱₖ}, k = 1…n-1.

Known parameters
* Lebesgue measure dθ/2π:                   δₖ = 0 for all k, any α.
* Poisson measure (1-|r|²)/|z-r|² dθ/2π:    δ₁ = -r, δₖ = 0 (k ≥ 2), any α.
  This is the harmonic measure of r: integrating boundary data against it
  solves the Dirichlet problem in the disk at r.
"""
module UnitCircleQuadrature

using LinearAlgebra

export szego_hessenberg, cmv, szego_rule, rational_szego_rule, mobius_matrix, apply_rule,
       golub_meurant, lebesgue_deltas, poisson_deltas,
       poisson_polynomial_closed_form, poisson_equal_pole_closed_form

# d[1] = δ₀ = 1, d[2:n] = δ₁…δ_{n-1}, d[n+1] = u
full_delta(δ, u) = ComplexF64[1; δ; u]

"""
    szego_hessenberg(δ, u)

Unitary truncated Hessenberg matrix Hₙᵘ, n = length(δ)+1 ([S15] eq. 3.1, δₙ → u).
0-based entries: h_ij = -conj(d_j) d_{i+1} ∏_{k=j+1}^{i} η_k (j ≤ i), h_{i,i+1} = η_{i+1}.
"""
function szego_hessenberg(δ::AbstractVector, u)
    d = full_delta(δ, u)
    n = length(d) - 1
    η = @. sqrt(max(0.0, 1 - abs2(d)))
    H = zeros(ComplexF64, n, n)
    @inbounds for j in 1:n                 # Julia index j ↔ 0-based j-1
        p = 1.0
        for i in j:n
            H[i, j] = -conj(d[j]) * d[i+1] * p
            i < n && (p *= η[i+1])         # multiplies η_{i} (0-based) for the next row
        end
        j < n && (H[j, j+1] = η[j+1])
    end
    H
end

"""
    cmv(δ, u)

Unitary truncated CMV (five-diagonal) matrix Cₙᵘ = C_e C_o ([S15] eq. 3.2).
"""
function cmv(δ::AbstractVector, u)
    d = full_delta(δ, u)
    n = length(d) - 1
    Ce = Matrix{ComplexF64}(I, n, n)
    Co = Matrix{ComplexF64}(I, n, n)
    for k in 1:n                            # block G_{k-1,k} on 0-based rows k-1, k
        M = isodd(k) ? Co : Ce
        dk = d[k+1]
        ek = sqrt(max(0.0, 1 - abs2(dk)))
        if k < n
            M[k:k+1, k:k+1] = [-dk ek; ek conj(dk)]
        else                                # truncation: only -u survives
            M[k, k] = -dk
        end
    end
    Ce * Co
end

"Nodes = eigenvalues, weights = |first component|² of unit eigenvectors."
function rule_from_unitary(U::AbstractMatrix)
    F = eigen(U)
    W = F.vectors
    w = [abs2(W[1, j]) / sum(abs2, @view W[:, j]) for j in axes(W, 2)]
    z = F.values ./ abs.(F.values)          # project onto T (on T up to rounding)
    p = sortperm(angle.(z))
    return z[p], w[p]
end

"""
    szego_rule(δ, u=1; form=:hessenberg)

n-point polynomial Szegő rule, n = length(δ)+1 ([S15] Thms 4.6/4.7).
Exact for zᵏ, |k| ≤ n-1.
"""
function szego_rule(δ::AbstractVector{<:Number}, u::Number=1.0; form::Symbol=:hessenberg)
    U = form === :hessenberg ? szego_hessenberg(δ, u) : cmv(δ, u)
    return rule_from_unitary(U)
end

"""
    mobius_matrix(M, α)

V = N⁻¹ (M + A)(I + Aᴴ M)⁻¹ N, A = diag(0, α₁, …, α_{n-1}), N = diag(√(1-|α|²)).

Scalar version z = (h+α)/(1+ᾱh).  The eigenvalues equal the generalized
eigenvalues of the pencil (A + M, I + AᴴM) of [S15] Thm 7.2.  With non-commuting
A and M the ordering printed in [S15] eq. (7.2) is NOT unitary; this one is (to
machine precision), so the weights are again |first eigenvector component|²
([S15] Prop. 8.4).
"""
function mobius_matrix(M::AbstractMatrix, α::AbstractVector)
    n = size(M, 1)
    length(α) ≥ n - 1 || throw(ArgumentError("need length(α) ≥ n-1"))
    a = ComplexF64[0; α[1:n-1]]
    A = Diagonal(a)
    ν = @. sqrt(1 - abs2(a))
    V = (M + A) / (I + A' * M)
    Diagonal(1 ./ ν) * V * Diagonal(ν)
end

"""
    rational_szego_rule(δ, α, u=1; form=:hessenberg)

n-point rational Szegő rule, n = length(δ)+1, poles α[1:n-1] in D.  Exact on
L_{-(n-1),n-1} ([S15] Thm 8.2, Cor 8.3).  `u` replaces δₙ in the Hessenberg/CMV
matrix; [S15] parametrises the para-orthogonal function φₙ + vφₙ* by v instead.
"""
function rational_szego_rule(δ::AbstractVector{<:Number}, α::AbstractVector{<:Number}, u::Number=1.0; form::Symbol=:hessenberg)
    U = form === :hessenberg ? szego_hessenberg(δ, u) : cmv(δ, u)
    return rule_from_unitary(mobius_matrix(U, α))
end

apply_rule(f, z, w) = sum(w .* f.(z))

"Golub–Meurant: Iₙ(f) = e₁ᵀ f(U) e₁ for a matrix function (e.g. `exp`)."
golub_meurant(fmat, U) = fmat(U)[1, 1]

lebesgue_deltas(n::Integer) = zeros(ComplexF64, n - 1)
function poisson_deltas(n::Integer, r::Number)
    d = zeros(ComplexF64, n - 1)
    n ≥ 2 && (d[1] = -ComplexF64(r))
    return d
end

"Roots of a monic polynomial, coefficients highest power first, via the companion matrix."
function poly_roots(c::AbstractVector{<:Number})
    n = length(c) - 1
    n <= 0 && return ComplexF64[]
    c1 = ComplexF64.(c ./ c[1])
    C = zeros(ComplexF64, n, n)
    C[1, :] .= .-c1[2:end]
    for i in 2:n
        C[i, i-1] = 1
    end
    return eigvals(C)
end

"""
Polynomial Szegő rule for the Poisson measure ([B94] §3 and eq. 3.8).
Nodes are the zeros of (z - r) z^{n-1} + w(1 - r̄z); weights
(1-|r|²)/(1-|r|²+(n-1)|xⱼ-r|²).
"""
function poisson_polynomial_closed_form(n, r, w=1.0)
    c = zeros(ComplexF64, n + 1)
    c[1] = 1; c[2] += -r
    c[end-1] += -w * conj(r); c[end] += w
    x = poly_roots(c)
    A = @. (1 - abs2(r)) / (1 - abs2(r) + (n - 1) * abs2(x - r))
    p = sortperm(angle.(x))
    x[p], A[p]
end

"""
All αₖ = r for the Poisson measure at r ([B94] concluding example): nodes
xⱼ = (r - tⱼ)/(1 - r̄tⱼ), tⱼⁿ = ŵ, weights 1/n.  The trapezoidal rule pulled back
through the disk automorphism sending 0 to r.
"""
function poisson_equal_pole_closed_form(n, r, ŵ=1.0)
    t = complex(ŵ)^(1 / n) .* cis.(2π .* (0:n-1) ./ n)
    x = @. (r - t) / (1 - conj(r) * t)
    p = sortperm(angle.(x))
    x[p], fill(1 / n, n)
end

end # module
