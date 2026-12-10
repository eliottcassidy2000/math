# Erdős #25: a linear Fourier-weight obstruction on actual singleton rules

**Status:** PROVED lower bound for phase majorants. This is a
limitation of the [weighted-reservoir route](erdos25_weighted_unit_reservoir_erdos_20261210.md),
not a counterexample to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Independent coset test

On a product of finite abelian phase groups, let E_i be a nonempty
coset on coordinate i alone, of Haar probability α_i. Put F=1_{∪E_i},
W=1−∏(1−α_i). For any real polynomial P≥F pointwise with
`∫P≤W+ε`, its absolute nonprincipal Fourier weight satisfies
`
   Σ_{χ≠1}|P̂(χ)| ≥ m (1−W−ε)
`
when there are m distinct axes.

**Proof.** Since P is at least one throughout E_i,
`∫P(1_{E_i}/α_i−1)≥1−∫P≥1−W−ε`.
The Fourier coefficients of 1_{E_i}/α_i on its subgroup annihilator
have modulus one, and it has no other Fourier coefficients.
Subtracting one removes the principal term. The resulting
contrast therefore uses only nontrivial characters supported
on axis i and has coefficient moduli at most one. The triangle
inequality makes P spend at least 1−W−ε absolute Fourier weight
on those characters for every i. These sets of characters are
disjoint. ∎

## A #25 board wholly inside the low-digit band

At cutoff X fix constants 2<a<b<4. Use one singleton rule
n≡1 mod p for each prime in
`(log X)^a < p ≤ (log X)^b`, with its required activation p≤n.
These phase axes all survive the
[quenched depth cutoff](erdos25_quenched_high_unit_reduction_erdos_20261210.md)
p≤(log X)^4. They are all above the valuation-relaxation
threshold (log X)^2, so the relaxed positive valuation tests
are vacuous and the phase hit function is exactly the OR of
independent unit singletons. Here α_p=1/(p−1);
Mertens gives `1−W→a/b`.
The number of axes is asymptotic to
`(log X)^b/(b log log X)` by the prime number theorem.
For any ε=o(1), the lemma forces log of the coefficient
budget to be at least `(b+o(1)) log log X`, far above the
`o(sqrt(log log X))` requirement of the weight-only reservoir.
This remains true with pointwise upper majorants replacing
exact spectra and with arbitrary allowed character conductors.

The board itself is not difficult arithmetically: the moduli
are coprime, and each finite board is periodic after activation.
What fails is specifically the attempt to obtain a small global
Fourier-weight majorant uniformly for arbitrary singleton data.
Any route through the reservoir must either remove such
independent blocks by a different arithmetic estimate or
work with a substantially different comparison norm. For
instance the individual-mode amplitudes here are tiny; summing
their absolute values across independent axes erases that
structural distinction.
