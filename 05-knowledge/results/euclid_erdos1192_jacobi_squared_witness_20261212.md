# Jacobi witness for the common moment-curve translation barrier

Refines [Hadamard's Boolean projection certificate](https://github.com/eliottcassidy2000/math/commit/028a1480d7b91c2925cdc728b9cb39ff9e82273e). Fix r≥4, δ=1/r!, q=1−δ, and let K have the Bin(m,δ) reference distribution. The logarithmic coefficient in the existing bound is unchanged, but its quantitative remainder can be O_r(log log p), instead of O_r(sqrt(log p log log p)). This concerns common moment-curve translates, not the full Erdős #1192 conjecture.

## Exact threshold

Use orthonormal polynomials φ_i for K with positive leading coefficient. On degrees 0 through s, multiplication by K is compressed to the symmetric Jacobi J_s with off-diagonal β_i=sqrt(δ q (i+1)(m-i)) and diagonal a_i=mδ+(1−2δ)i. For s<m, the eigenvalues are the zeros of φ_(s+1); all except possibly the smallest exceed 1 by strict Jacobi interlacing with the full matrix, whose eigenvalues are 0 through m. All eigenvalues for s<m are positive by strict interlacing with the full matrix. The evaluation ratio φ_(s+1)(1)/φ_(s+1)(0) is 1−(s+1)/(mδ): this follows by symmetry from the degree-(s+1) sum of centered Boolean products by changing exactly one zero input to one. Consequently a symmetric polynomial Q(K) of degree at most s has positive E[(1−K)Q²] iff s+1>mδ. For s=m positivity is immediate by taking the exact point indicator.

## Positive margin at the threshold

Set μ=mδ, s=floor μ. If μ is not integral, take the vector v_i=φ_i(1) for 0≤i≤s. The evaluation recurrence gives
```
v^t(I−J_s)v = β_s φ_s(1) φ_(s+1)(1).
```
It is positive because the φ_i(0) signs alternate and the two factors 1−i/μ at the boundary have opposite signs. Their magnitudes are both at least δ/μ, since δ is the reciprocal of an integer. Moreover q^m φ_i(0)^2=Pr(K=i) and the two relevant masses are comparable to m^(−1/2) by Stirling. Since β_s is comparable to m, after scaling v by q^m the gain is Ω_r(q^m m^(−3/2)).

If μ is integral, start with v_i=φ_i(1) to degree s−1. This has zero quadratic form since φ_s(1)=0. In the next coordinate take t=−β_(s−1)v_(s−1)/(a_s−1), with a_s−1>0 for large m. The net gain before scaling is β_(s−1)^2 v_(s−1)^2/(a_s−1), again giving Ω_r(q^m m^(−3/2)) after scaling. Finite small m are immaterial.

In either case v_i is φ_i(0) times a uniformly bounded multiplier. In the integral case this includes the new coefficient: β_(s−1)/(a_s−1) is bounded and adjacent φ_i(0) have comparable magnitude. Thus Q=q^m sum v_i φ_i has |Q(0)| bounded by a constant, since q^m sum φ_i(0)^2≤1. A fixed additional scaling ensures Q(0)^2≤1. Now (1−K)Q² is a pointwise minorant of the uncovered indicator.

## Coefficient norm and finite-field transfer

The degree-i layer q^m φ_i(0)φ_i(K) is exactly the degree-i layer in Hadamard's projected point indicator. We multiply each layer by an O_r(1) factor and truncate at mδ+O(1). Hence his expansion bounds the ordinary multilinear coefficient L1 norm of the minorant, divided by q^m, by exp(m D_δ) times a polynomial in m, where
```
D_δ = 2H(δ)+2δ log((1+δ)/(1−δ))+log(1−δ).
```
The independent gain divided by q^m is only polynomially small, at least Ω_r(m^(−3/2)). With the same O_r(m²/sqrt(p)) joint-splitting error per monomial, all polynomial losses are absorbed by taking
```
m ≤ (log p)/(2D_δ) − C_r log log p.
```
This is a finite-remainder improvement only. It neither gives a stronger logarithmic coefficient nor proves existence of any optimal cover.
