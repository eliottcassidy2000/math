# Erdős #25: the prime reservoir needs only one-sided character cancellation

**Status:** PROVED larger effective conductor range in the
[sparse](erdos25_sparse_unit_spectrum_erdos_20261210.md),
[weighted](erdos25_weighted_unit_reservoir_erdos_20261210.md), and
[adaptive](erdos25_adaptive_unit_information_erdos_20261210.md)
unit-reservoir bounds. Unrestricted
[Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) is OPEN.

In those estimates one may replace the individual conductor cap
(log X)^B by `exp((log X)^η)` for any fixed 0<η<1/2.
The other hypotheses on Fourier size, weights, or dependence are
unchanged. This does not require a zero-free assumption excluding
exceptional real zeros.

## Prime input with its sign retained

Use the classical effective character prime number theorem with
its possible exceptional term (see
[Page's prime progression theorem](https://doi.org/10.1112/plms/s2-39.1.116)).
In its standard character form, for nonprincipal primitive χ of
conductor q≤exp(c₀ sqrt(log t)),
`
 Ψ(t,χ)=−1_{exceptional β} t^β/β + O(t exp(−c₁ sqrt(log t))).
`
The exceptional term, if present, is negative real. Thus
`Re Σ_{p≤t} χ(p) log p ≤ O(t exp(−c₂ sqrt(log t)))`,
where prime powers are absorbed. Crucially, the reservoir needs
this upper bound, not an absolute estimate on the character sum.

Choose b with 2η<b<1, and set
`Y=exp((log X)^b)`. All allowed conductors are below Y and
inside the effective range for every t≥Y. Abel summation gives
`Σ_{Y<p≤X} Re χ(p)/p ≤ O(1)` uniformly. For the lower-end
boundary, use the absolute Chebyshev bound at Y rather than
differentiating a potentially varying exceptional-zero convention.
By Mertens, `Σ_{Y<p≤X}1/p=(1−b) log log X+O(1)`.
It follows that the mass weighted by `1−Re χ(p)` is bounded
below by a positive multiple of log log X. The integrand is at
most 2; on the set where |1−χ(p)|<1 it is below 1/2.
Therefore the primes with |1−χ(p)|≥1 have harmonic mass
≫_b log log X, uniformly for every allowed nonprincipal
character. An exceptional real character may be biased
towards −1 on primes, which **helps** this separation.

## Transfer to the sieve

Use the flags between Y and X in the earlier reservoir proofs
instead of the Siegel–Walfisz range. For each individual
character the separated flag count has mean ≫_b log log X
and exponential concentration; the flag count itself is
Θ_b(log log X). Every selected prime exceeds every conductor,
so its normalized unit contribution on such a character is
χ(p). The subsequent uniform-subset attenuation, Fourier
majorant comparison, and forcing cost are unchanged except
for constants depending on b. No union bound over all
reduced classes is needed. This is also the required
one-character estimate in the weighted and adaptive variants.

In particular, the
[quenched smooth-conductor pruning](erdos25_quenched_smooth_conductor_pruning_erdos_20261210.md)
produces individually admissible conductors far below this
new limit, even for products of many low modes. The unresolved
task is controlling which products the full marked union needs,
and their weight or dependence on the high reservoir. The
conductor range is no longer a limitation at that pruning scale.

## Addendum: subpower individual conductors

A sharper standard character form, recorded by
[Bennett, “The prime number theorem”](https://www1.cmc.edu/pages/faculty/lenny/AMS_Vaaler-talks/Saturday/3-bennet.pdf#page=36),
retains the same negative exceptional term with error
`O(t (log q)^4 exp(−c log t/(sqrt(log t)+log q)))`.
For q≤exp((log X)^η) with **any fixed η<1**, choose a fixed
η<b<1 and Y=exp((log X)^b). Throughout t≥Y the exponential
saving dominates the polynomial logarithmic factor. The same
Abel summation and separation proof now supplies Θ(log log X)
flags, with constants allowed to depend on b,η. Thus the
main stated range extends from η<1/2 to any fixed η<1 without
a loss to the order of the reservoir size.

There is also a range/size tradeoff. With T=log X and L=log T,
allow q≤exp(T/L^κ) for fixed κ>1. Choose 0<ε<κ−1 and
Y=exp(T/L^(κ−1−ε)). For t≥Y the exponent in the displayed
character error is at least a constant times L^(1+ε):
log t/log q≥L^(1+ε), and sqrt(log t) is much larger than
L^(1+ε). This still dominates (log q)^4. The reciprocal
prime mass between Y and X is now
(κ−1−ε)log L+O(1). Hence use M≍log L rather than L as the
flag budget: the forcing cost is O(k/sqrt(log L)), and
the one-character failure terms are exp(−c k)+exp(−c log L).
This variant allows much larger individual conductors if
the mode count or weighted complexity is small enough to
choose k=o(sqrt(log L)). Joint spectra remain uncontrolled.
