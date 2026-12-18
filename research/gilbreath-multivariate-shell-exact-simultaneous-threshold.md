# Exact simultaneous Diophantine threshold for any fixed prime support

The [two-prime converse](https://github.com/eliottcassidy2000/abstract-structures/blob/fe31bc7eebc96a3fa2bb4dd762363360887981d4/abstract-concepts/gilbreath-two-prime-shell-exact-rotation-threshold.md) and [sharp power result](https://github.com/eliottcassidy2000/math/blob/19366121558a05b47c3bb5e498c11a552c5c9bdc/research/two-prime-drift-shell-sharp-irrationality-threshold.md) have an exact higher-dimensional counterpart. For a fixed support p_1,...,p_k, k≥2, put d=k−1, a_i=log p_i, α=(a_i/a_k)_(i≤d), and ε(q)=max_i||q α_i||. For every τ>0 the following are equivalent:

1. ε(q) ≫ q^(−τ) for all q≥1.
2. For every T→∞ and 0<ℓ≤1 with ℓT^(1/τ)→∞, the shell count for positive exponents with T−ℓ<Σa_i e_i≤T is asymptotic to ℓT^d/(d!∏a_i).

Under the same condition, the joint uniform-simplex and uniform scaled-log-depth law holds. If τ_* is limsup_q (−log ε(q))/log q, this gives the exact power threshold for every support: at ℓ=T^(−β), uniform counts hold for β<1/τ_*, and arbitrarily high shells are empty for β>1/τ_*. No statement at the critical fixed multiple is asserted. The scalar two-prime result reappears because ε(q)=||qα||. In higher dimension the threshold is controlled by simultaneous logarithm approximation, not by whichever one prime pair is used in a slicing proof.

## Dual thin-shell lattice

Set s=ℓ/a_k. Map (n,m)∈Z^d×Z to
```
(n/T, (α·n+m)/s).
```
The lattice has covolume 1/(T^d s), and its dual vectors are exactly
```
(T(z−qα), s q),   z∈Z^d, q∈Z.
```
For q≠0, the maximum-coordinate length is at least max(T ε(|q|),s|q|), hence ≫(T s^τ)^(1/(1+τ)) under condition 1. At q=0 it is at least T. Thus the dual minimum diverges in the stated width range. By [Banaszczyk's Euclidean lattice transference theorem](https://doi.org/10.1007/BF01445125), the primal covering radius is O_k(1/λ_1(dual)) and tends to zero. Each translated lattice count in the normalized shell is its volume divided by covolume, up to a relative o(1): the Voronoi cells of counted points differ from the region only in a covering-radius boundary neighborhood. After translating the last coordinate by −T/ℓ, the region tends to the product of (−1,0] and the simplex x≥0, Σ_(i≤d)a_i x_i≤1. In fact the positivity cuts are x_i≥1/T and Σa_i x_i≤1+(ℓ y−a_k)/T, with y the translated shell coordinate. The boundary volumes therefore obey a uniform O(r+1/T) estimate at thickness r. The limit volume is 1/(d!∏_(i≤d)a_i), proving the count. Cutting by fixed share inequalities and fixed relative depths gives the asserted joint law by the same argument. Fixed drift multipliers only translate T by a constant.

## Empty-shell converse from one joint approximation

If condition 1 fails, pick q→∞ with q^τ ε(q)→0. Write z_i for the nearest integer to q α_i. Fix a small positive c depending only on the a_i, and choose T within a_k of c/ε(q) with fractional part {qT/a_k}=1/2. Every possible shell point has n_i≤T/a_i, so
```
|q α·n−z·n| ≤ ε(q) T Σ_(i≤d) 1/a_i < 1/8
```
for large q. But the shell of width a_k/(4q) requires its fractional part after multiplication by q/a_k to lie in (1/4,1/2]. This misses every point. The width satisfies ℓT^(1/τ)→∞ along this subsequence. This contradicts condition 2. The power threshold follows by choosing τ on the appropriate side of τ_*; for the empty direction take τ<τ_* with 1/β<τ, so that the empty interval of width ≍1/q contains even the specified T^(−β) shell on that subsequence. Simultaneous Dirichlet gives τ_*≥1/d, and a power lower bound for one coordinate from linear forms in logarithms makes it finite.

## Unequal marks: a direct sufficient test

For a named class e_i modulo m_i, substitute e_i=r_i+m_i n_i. In the same frame the dual vectors become
```
((T/m_i)(z_i−q m_i α_i/m_k))_(i≤d),  ℓq/(a_k m_k).
```
If max m_i=o(T) and the shortest nonzero dual length tends to infinity, every named class has the predicted count divided by ∏m_i, uniformly in its named residues. Translation by the chosen representatives is O(max m_i/T) in the long direction, and the same Voronoi proof applies. This is a direct anisotropic criterion, not a sharp converse for arbitrarily changing unequal moduli. A simpler sufficient condition under condition 1 is to take m=lcm_i(m_i) and require (ℓ/m)(T/m)^(1/τ)→∞: prove uniformity for the common register and project onto the unequal one. These are statements about fixed-support wheel phases, not occurrence of consecutive primes.
