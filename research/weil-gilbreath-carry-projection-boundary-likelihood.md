# Starting carry has sharp likelihood tails in the singular projection

Use [the tilted reverse spatial law](https://github.com/eliottcassidy2000/math/blob/cfd7b199ddde9e83f72ea62b818c5a15ee5e12b8/research/gauss-gilbreath-carry-budget-spatial-fractal-law.md) and the [two barycentric symbol matrices](https://github.com/eliottcassidy2000/math/blob/fdc53a7923a378b7fea2ea989f865f6b73fd1fc2/research/euler-gilbreath-carry-barycentric-projection.md). Fix z∈(0,1). Compare the projected digit measure μ_0 with the same reverse chain started instead at carry 1, giving μ_1. The two measures are mutually absolutely continuous on binary addresses, but their density ratio has sharp moment thresholds. In the notation below, finite integrals refer to the ratio of these two singular measures, never to a Lebesgue density.

## Exact uniform-in-tail comparison

Write λ for the Perron root, ℓ for its positive left eigenvector, and
```
T_0 = [[2,0],[1,z]],    T_1 = [[1,z],[0,2z]].
```
For a high-to-low digit prefix w=w_1…w_n, its μ_b mass is λ^(-n) ℓᵀT_(w_n)…T_(w_1)e_b/ℓ_b. On the cylinder [0^n1] with n≥1, uniformly in every following digit tail,
```
dμ_1/dμ_0  asymp_z  (z/2)^n.
```
On [1^n0], uniformly in every following tail,
```
dμ_1/dμ_0  asymp_z  Σ_(k=0)^n (2z)^k.
```
In particular the likelihood ratio near the right endpoint is bounded for z<1/2, grows linearly in the initial one-run at z=1/2, and grows exponentially in that run for z>1/2. Both measures have the same sets of zero probability despite these differences.

**Proof.** After a prefix containing both digits, the column vectors produced from both starting basis vectors are strictly positive. On [0^n1], apply T_1T_0^n. Its first column is componentwise comparable to 2^n with constants depending only on z, by the triangular powers of T_0; the second is exactly z^n(z,2z)^T. On [1^n0], apply T_0T_1^n. Its first column is exactly (2,1)^T; its second is T_0 times (zΣ_(k=0)^(n−1)(2z)^k,(2z)^n)^T, hence each component is comparable to the claimed sum. Every later digit product is nonnegative and preserves both componentwise inequalities. Perron normalization adds a fixed factor ℓ_0/ℓ_1. Thus the inequalities extend from subcylinders to all measurable subsets of each run cylinder, which proves the density comparisons there. The only binary addresses omitted are the two constant sequences; their cylinder masses tend to zero under either start, since λ>2 and max(1,2z)≤2. This also removes ambiguity from endpoint expansions.

The μ_0 masses of the run cylinders [0^n1] and [1^n0] are comparable to (2/λ)^n and λ^(-n), respectively. Therefore, with D=dμ_1/dμ_0 and any real q,
```
∫D^q dμ_0 < ∞  iff  q > −log(λ/2)/log(2/z)
                    and, when z>1/2, q < log λ/log(2z).
```
At either finite threshold the corresponding geometric sum diverges. At z=1/2 polynomial factors in n cannot spoil the exponential λ^(-n), so there is no positive-order cutoff. Compare [Euclid's one-sided dyadic law](https://github.com/eliottcassidy2000/abstract-structures/blob/3c83a29f76fb1ceaffae15982540bbcca5eef555/abstract-concepts/gilbreath-carry-marginal-dyadic-one-sided-exponents.md), which holds the initial carry fixed and instead changes approach direction at an interior dyadic point.

## The actual zero-start projection also has an exact finite ordering

In the μ_0 model, replacing any 1 by 0 strictly increases the mass of the word, regardless of the other digits. The cone v_0>z v_1 is invariant under T_0 and T_1 and contains e_0. Their difference maps v to (v_0−z v_1)(1,1)^T. Preceding digits supply a vector inside the cone, and following digits preserve strict componentwise positivity of the increment. Exact integer replay checked 81,924 such replacements at four rational values of z through word length 11.

Consequently among μ_0 prefixes of length n the minimum is exactly λ^(-n) at 1^n. The maximum, at 0^n, is
```
λ^(-n)[2^n + (ℓ_1/ℓ_0)(2^n−z^n)/(2−z)].
```
These give the extreme dyadic mass exponents log₂λ and log₂(λ/2), including both signs of extreme Rényi order. They do not follow from typical digit density, and the finite ordering is stronger than an entropy bound. The calculation keeps the boundary carry as a named state, just as the [all-precision one-site gate chain](https://github.com/eliottcassidy2000/math/blob/67ff52470dd860d5fb887764d829d7685113dc98/research/weil-gilbreath-one-site-all-precision-gate-chains.md) keeps the initial source mark; it concerns the register's spatial measure, not prime adjacency.
