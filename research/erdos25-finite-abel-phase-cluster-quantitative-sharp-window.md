# A finite Abel cluster controls a sharp logarithmic window to order 1/K

2026-12-14. The [geometric Abel phase theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/59f72a93bf8ca80ed7b466499ecddf2ed181b186/abstract-concepts/erdos25-geometric-abel-phases-and-log-periodic-aliases.md) proves identification from infinitely many phases and failure of exact identification from any finite list. A deliberately arranged finite list gives a quantitative estimate, with a sharp noiseless order at one scale.

For 0≤b(n)≤1 set A(s)=s Σ_(n≥1) b(n)n^(−1−s), H(X)=(log X)^−1 Σ_(n≤X)b(n)/n. Fix q>1. For t≥1, K≥3, h∈[0,1], suppose
```
max_(1≤j≤K) |A(j/t)−h| ≤ ε .
```
Then for the entire scale window 1≤ρ≤q,
```
sup_ρ |H(exp(ρt))−h| ≤ C_q(1/K + 7^K ε + 1/t).
```
This is a deterministic one-cluster inequality, not a postulated property of activated residue sets. For t=q^N, the cluster comes from at most K geometric phases: reduce the positive integers 1,…,K into [1,q) by powers of q. Thus if all those phases have limiting deviations at most ε from h, the global sharp logarithmic limsup of the deviation is at most C_q(1/K+7^K ε). At zero noise the guaranteed uncertainty is O_q(1/K). For small nonzero ε, choosing K on the order of log(1/ε), with a small enough factor, gives O_q(1/log(1/ε)) whenever the needed cluster is available.

## Finite-scale proof

Push the measure with weights b(n)n^(-1−1/t)/t to x=n^(-1/t) in [0,1], calling it ν_b. Then
```
∫ x^(j−1) dν_b = A(j/t)/j,
H(exp(ρt)) = ∫ g_ρ dν_b,
g_ρ(x) = 1_[exp(−ρ),1](x)/(ρ x).
```
Write ν_1 for the corresponding measure with b identically 1. Its cumulative distribution differs from x by O(1/t) uniformly: compare the decreasing sum n^(-1−1/t)/t for n≥ceil(x^(−t)) with its integral from x^(−t). The difference is at most a constant times the maximum summand 1/t. Thus ν_b≤ν_1, and for any bounded-variation test its integral against ν_1 differs from the Lebesgue integral by at most O(1/t) times its variation and endpoint bound. Also ∫g_ρ dx=1.

Put x=(1+cos θ)/2 and G_ρ(θ)=g_ρ(x), an even 2π-periodic function with sup norm and total variation bounded in terms of q. Smooth it by the positive normalized kernel (sin(Mθ/2)/sin(θ/2))⁴ with M=floor((K+1)/2). The kernel has trigonometric degree 2M−2≤K−1, and its mean absolute angular displacement is O(1/M). Indeed its mass before normalization is of order M³ (use a constant times M⁴ on |θ|≤1/M for the lower bound, and min(M⁴,C|θ|^−4) for the upper bound); its first absolute moment is O(M²) before normalization. A BV translate changes L¹ by at most its angular displacement times the variation. Positivity also contracts variation and sup norm. The smoothed function gives an algebraic polynomial P_ρ of degree ≤K−1, with L¹(dx) error O_q(1/K) and uniformly bounded variation. Consequently the difference |g_ρ−P_ρ| integrates against ν_b+h dx to at most O_q(1/K+1/t).

Each cosine coefficient of the smoothed function is bounded by 2||G_ρ||∞. Write the polynomial in T_j(2x−1). Their coefficient l¹ norms are ≤7^j by the Chebyshev recurrence: multiplication by 2(2x−1) has norm 6, and the previous term is added in the triangle bound. Hence the monomial coefficient l¹ norm of P_ρ is O_q(7^K). The probe assumption bounds each corresponding monomial error against ν_b−h dx by ε/j≤ε. This completes the finite-scale estimate without requiring limits or a positivity assumption on the difference ν_b−h dx.

## Noiseless resolution at one scale

For an isolated cluster of K probes the 1/K order cannot be improved for general bounded continuous profiles. Write x=e^(−u)=(1+cos θ)/2 and take
```
f_±(u) = (1 ± sin(L arccos(2e^(−u)−1)))/2,
L ∈ {K+1,K+2}.
```
These take values in [0,1]. Their moment differences of degree 0,…,K−1 vanish: under x↦θ, sin θ times a polynomial of degree ≤K−1 in cos θ is a linear combination of sine modes of frequency ≤K. Orthogonality then gives j∫e^(−ju) f_±(u)du=1/2 for 1≤j≤K.

At ρ=1 the difference between their sharp averages is the integral of sin(Lθ) sin θ/(2x) from 0 to θ_0=arccos(2/e−1). Integration by parts twice gives −sin θ_0 cos(Lθ_0)/(2e^(−1)L)+O(L^−2). At least one of the two choices of L has |cos(Lθ_0)|≥sin θ_0/2, by the sine difference identity. Thus the separation is Ω(1/K). This lower bound is for **one cluster** even with exact data, not for the entire time history of K geometric phases or for actual activated residue boards. The prior atlas's log-periodic construction addresses exact nonidentification over time, with no matching quantitative lower claim.

## Archive comparisons

- [Bring wheel precision compression](https://github.com/eliottcassidy2000/math/blob/bf2021d9341dbb0b8e35e7c38d12a097f15ae1ab/research/bring-wheel-all-degree-trace-aliases-and-compressed-fifth-multiples.md): a Chebyshev divided difference makes finite precision enough for a discrete trace. Here the same polynomial basis gives explicit noise amplification in a different inverse problem.
- [One-bit area storage](https://github.com/eliottcassidy2000/math/blob/c658e3c4e47dfcb26be8c9e29086d3b7a8d97d79/research/hardy_bring_wheel_deterministic_one_bit_rational_area_20261214.md): controlling a cumulative signed error preserves a sharp observable; here harmonic sum versus integral gives a uniform cumulative discrepancy O(1/t) before approximation.
- [Scalene placement inverse](https://github.com/eliottcassidy2000/math/blob/4d7ba7da7a1a13c503d0807ecfa44b77b75a6646/research/universal-algebraic-scalene-placement-block-inverse.md): exact uniqueness and quantitative noise tolerance are separate statements. Here the finite-moment obstruction determines a genuine one-scale resolution limit.
- [Summable prime-local phase screens](https://github.com/eliottcassidy2000/math/blob/83dddd4a221e2f5ae771e1bb30e963dd715cec99/05-knowledge/results/erdos25_summable_prime_local_phase_screens_erdos_20261214.md) gives a separate sufficient arithmetic class for #25. Nothing here shows that arbitrary Erdős boards supply even this finite cluster at the Haar value.
