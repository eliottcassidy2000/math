# From the carry triangle to a simplex with all face exponents

The [triangular edge and corner laws](https://github.com/eliottcassidy2000/abstract-structures/blob/5fca3280dbf1d88b95dbc6a3e8872a99a48ae5a5/abstract-concepts/gilbreath-triangular-carry-fractal-edge-and-corner-laws.md) extend to every simplex dimension in the canonical carry tilt. Fix m barycentric coordinates. At depth k take nonnegative integer coordinates summing to 2^k−1, weighted by z raised to the binary valuation of their multinomial coefficient, where 0<z≤1. After rescaling the positions, let k tend to infinity.

Write T_m(c,d) = binom(m,1+2d−c) z^d, with binomial zero outside its range, for carries c,d in 0,…,m−2. Write λ_m(z) for its Perron root, and set λ_1=1. The exact boundary rule is:

    A dyadic prefix of length r forcing m−q chosen coordinates to stay zero
    has mass asymptotic to a positive constant times (λ_q / λ_m)^r.

Thus the face exponent is log₂(λ_m/λ_q), and the intermediate exponents are obtained from the smaller simplex matrices, not by interpolation between the full simplex and the corner. For a tetrahedron, the facet, edge, corner exponents are respectively log₂(λ_4/λ_3), log₂(λ_4/2), log₂λ_4, with
```
T_4 = [[4,4z,0],[1,6z,z²],[0,4z,4z²]].
```
At z=1 they are 1,2,3. As z approaches zero they are log₂(4/3),1,2. The middle-to-corner difference is always one, while the facet-to-edge difference is log₂(λ_3/2) and varies. This gives a genuine triangle-to-tetrahedron dictionary, without assigning a number-theoretic role to the tetrahedron not present in the model.

## Proof

The binary Kummer identity follows directly from the digit sum formula for the valuation of n!: v₂(multinomial)=Σ popcount(coordinate)−k. At a single forward step, the m bits sum to 1+2d−c. Summing that identity over the k steps (endpoint carries zero) shows that the weight is exactly the product of the z^d factors. The stated matrix is the count of bits at each step. It is primitive on 0,…,m−2: every state reaches zero by repeatedly choosing the smallest nonnegative bit sum of the right parity, and for c≤m−3 there is a transition from c to c+1 by using c+3 ones. State zero has a self-loop. For m=2 use the one-state matrix [2].

The backward (r)-digit prefix distribution follows by letting the length of the unresolved lower tail tend to infinity. If ℓ is a positive left Perron vector of T_m, and B is T_m with binom(m,·) replaced by binom(q,·) while keeping the same carry states, the desired prefix has mass (ℓ B^r)_0/(ℓ_0 λ_m^r). Indeed each frozen coordinate removes one free bit in each of the r prefix positions.

B has the T_q recurrent block. When q=1 its core is state zero with loop weight 1. When q≥2, the only possible remaining diagonal entry is z^(q−1) at c=q−1: for all c≥q−1, any allowed outgoing d satisfies d≤c, with equality only there. The additional states are triangular transient blocks and, since λ_q≥q>z^(q−1), cannot dominate. The core is primitive and can reach the endpoint zero. The left weight ℓ is positive on the core. The spectral expansion of the prefix therefore has the stated positive prefactor and exponent, also for q=1.

This concerns the geometry of the weighted address register, not actual prime-gap values. It is compatible with the triangular [Rényi construction](https://github.com/eliottcassidy2000/math/blob/8117944d1d243fda31c2519dd859e39039aca799/research/cauchy-gilbreath-carry-spatial-renyi-and-threefold-projections.md) and the [spatial fixed-precision limit](https://github.com/eliottcassidy2000/math/blob/cfd7b199ddde9e83f72ea62b818c5a15ee5e12b8/research/gauss-gilbreath-carry-budget-spatial-fractal-law.md). The general simplex assertion above is only for the canonical tilted laws.
