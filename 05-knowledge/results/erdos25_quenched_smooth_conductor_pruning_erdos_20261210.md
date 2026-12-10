# Erdős #25: prune the largest individual low-digit conductors

**Status:** PROVED uniform pruning and a further
[quenched localization](erdos25_quenched_high_unit_reduction_erdos_20261210.md).
No common conductor bound and no proof of unrestricted
[Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Let z=(log X)^4, L=log log X and, for X large, set
`Q=exp(16 L²/log L)`. For singleton rules with distinct moduli m≤X,
write e=m/gcd(a,m) for the reduced label modulus and let
`d=∏_{p≤z} p^{min(v_p(e), floor(log z/log p))}`
be its low-digit mark conductor. All rules with d>Q can be dropped
at harmonic cost and Haar cost at most (log X)^{−3+o(1)},
uniformly over arbitrary common unit rotations. The same pruning
cost holds for the ordinary arithmetic count.

## Proof

A single activated singleton rule has normalized harmonic mass
at most 1/m, since its jth eligible point is ≥jm, and ordinary
mass at most 1/m. Its Haar cost is also 1/m. Every excluded m
is divisible by some z-smooth d>Q, independent of the rotating
unit or the actual residues hit. Thus the total deletion cost
is at most
`
 Σ_{d>Q, P⁺(d)≤z} Σ_{m≤X,d|m} 1/m
   ≤ H_X · Σ_{d>Q,P⁺(d)≤z} 1/d .
`
The inequality uses distinct original moduli. Importantly d
divides m, not necessarily the integer n being counted; these
are not a multiples envelope in n.

Put σ=(log L)/(4L). Rankin's trick and the finite Euler product
give
`
 Σ_{d>Q,P⁺(d)≤z} 1/d
  ≤ Q^{−σ} ∏_{p≤z}(1−p^{−1+σ})^{-1}.
`
The product is `exp(o(L))`. In detail its logarithm is
O(1+Σ_{p≤z}p^{−1+σ}); the prime powers beyond the first are
uniformly summable as σ→0. Chebyshev's prime counting upper
bound and partial summation give
`Σ_{p≤z}p^{−1+σ} ≪ log log z + e^λ/λ`
for λ=σ log z≥2: in the integral
`∫_{log 2}^{log z} exp(σu)du/u` split at u=1/σ and substitute
v=σu in the upper piece. Here λ=log L, so the upper bound is
O(log L+L/log L)=o(L). Finally σ log Q=4L while
H_X=exp(L+o(1)), giving the stated bound. ∎

## Consequence and remaining gap

Pruning commutes with taking the high-unit conditional mean,
because d depends only on a rule's fixed gcd and modulus.
Combining it with the quenched digit concentration leaves,
almost surely, a conditional-mean comparison for deterministic
marks with **individual conductors ≤exp(O(L²/log L))**.
The joint CRT conductor may still be much larger, and the
Fourier products of intersecting marks are not automatically
bounded by this individual limit. Even basic Siegel–Walfisz
at a fixed logarithmic exponent does not uniformly cover the
larger limit here. This pruning narrows the conjectural
comparison but does not settle it.

The idea is to price discarded height on the modulus ledger
instead of charging every arithmetic witness: many potential
rules share a large smooth divisor, so count all its multiples
among the distinct moduli once via the smooth reciprocal tail.
