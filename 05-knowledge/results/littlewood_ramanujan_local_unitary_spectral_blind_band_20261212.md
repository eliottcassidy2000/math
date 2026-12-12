# A blind band in finite Satake moment reads, even on the local unitary dual

December 12, 2026. This is a negative control for the **Generalized Ramanujan Conjecture over number fields**, not an automorphic counterexample. Fix a non-Archimedean local field with residue cardinality q. For every h≥2 and real 0<s<1/2 there are two irreducible unitary spherical representations of GL_(2h), both with trivial central character, whose power-sum reads agree for m=1,…,h−1. One is tempered and the other is not.

## Construction

Let ζ be a primitive h-th root of unity and ρ=q^s>1. Take the two Satake multisets
```
A = {ζ^j, ζ^j : 0≤j<h},
B = {ρζ^j, ρ^(−1)ζ^j : 0≤j<h}.
```
For each j, let χ_j be the unramified unitary character taking the value ζ^j on a uniformizer. The double χ_j block in A is a tempered spherical principal-series block. In B the pair is the unramified twist by χ_j of the GL₂ complementary series of exponents ±s, which is irreducible spherical and unitary in this narrow range. The normalized parabolic product of these unitary blocks stays irreducible and unitary, by the Bernstein irreducibility input in [Tadić's spherical unitary classification](https://numdam.org/articles/10.5802/aif.1046/); its Satake multiset is the union of the block readouts. Both central characters are unramified with uniformizer value ∏ζ^(2j)=1.

For 0<m<h geometric summation makes both power sums zero. At m=h the reads are respectively 2h and h(ρ^h+ρ^(−h)), hence the first separation occurs there. The positive unramified local Rankin–Selberg logarithmic reads |p_m|² have the same blind band. The construction has no globalization claim; local unitarity cannot be substituted for global cuspidality.

## What a complete moment ladder would give

For a finite multiset α, put `p_m=Σ α_i^m`. The generating function `Σ_{m≥0}p_m z^m=Σ_i(1−α_i z)^(−1)` has its nearest pole at modulus 1/max|α_i|; equal roots add with positive integer multiplicity, so their poles do not cancel. Thus `limsup |p_m|^(1/m)=max|α_i|`. At an unramified place a uniform subexponential-in-m upper bound on this entire ladder would force max|α_i|≤1, and a unitary central character then forces equality for each modulus. Neither the finite blind-band example nor the generating-function identity supplies the needed global input.

The next test is to audit whether a proposed detector actually controls a growing power ladder or instead sees only a few low coefficients. In [Blomer–Brumley, §1.2–1.3 and §6](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n1-p18-p.pdf), the amplifying congruence test targets one prime-power coefficient at a time, but the competing global terms still leave a positive exponent. Changing the test family requires a new bound for those terms; it is not a change of normalization. The paper's rank-2,3,4 bounds over arbitrary number fields are not temperedness.
