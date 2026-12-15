# Project 04: the exact fixed rank-two menu is a cylinder antichain

**Local theorem, source interface only.** Take the [Project 04 linear coefficient register](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b0983db4e125c897b2e1c1d6f244b938e0340d99/sources/heraclitus-project04-finite-coefficient-descent-profile-20261215.md) over a DVR R. Assume the full read map B:R²→R^M has rank two modulo π (so both generators stay primitive). A menu is a fixed list of integral numerical reads. For each requested pair (degree cutoff s, precision π^k), one may select two reads from the menu, but not take new linear combinations of menu entries. Require a minimal generating pair with as many equations of degree ≤s as possible. If serving all cutoffs at once at a given precision is required, the most restrictive active cutoff at that precision suffices for the pair.

For each relevant s, let v₁(s)≤v₂(s) be the Smith exponents of the block of coefficients in degrees >s, allowing infinity. A nontrivial **one-low-read** requirement occurs precisely at v₁<k≤v₂. In a Smith basis it is one congruence ℓ_s(a,b)≡0 mod π^(k−v₁), where ℓ_s is primitive. On the primitive projective reads this is a single π-adic cylinder, not merely its first residue direction.

Among all demanded cylinders discard duplicates and every cylinder that strictly contains another demanded one. When precisions are unbounded, an indefinitely shrinking family at a fixed cutoff is represented by its exact center. Then:

- With **no demanded cylinder**, the minimum menu size is 2.
- If the remaining cylinders lie on **one** residue direction, the minimum is their number **plus one**.
- If they occupy **at least two** residue directions, the minimum is just their number.

The formula applies to any finite list of tests and to the full collection of cutoffs and precisions for a fixed finite polynomial.

## Why this is exact

A pair generates at precision k iff its reductions are independent, by the full mod-π rank. If k≤v₁, every read is low and no restriction is needed. If k>v₂, no primitive read is low and any independent pair attains the target (zero low generators). In the intermediate case, Smith form requires one primitive read in the stated cylinder and another of a different residue direction. These cases also follow from the [Smith degree-profile lemma](https://github.com/eliottcassidy2000/math/blob/0c2d57832aefdadeabe5cb0a4872fb078615b958/research/project04-smith-degree-banks.md).

Cylinders are laminar: when they meet at a projective point, their congruence widths are comparable, and the deeper one lies inside the shallower. Each inclusion-minimal cylinder needs its own numerical read. For each degree cutoff and an entire unbounded sequence of precisions, there is no infinite choice issue: a finite v₂ gives the narrowest cylinder at k=v₂; v₂=∞ and unbounded k force the exact line, which is already defined over R by its Smith row. Degree cutoffs at which the coefficient block does not change add nothing. Choose a primitive center in each minimal cylinder. All demands are hit, and an independent companion is either available in another residue class among the chosen centers or must be added. For fixed k the low-read sets at the successive active cutoffs are nested; thus selecting a read in the smallest meets the entire degree profile. This is a minimum menu, not a lower bound against arbitrary new linear combinations.

## Euclid’s single-residue family, now at every precision

The [rotating-lift example](https://github.com/eliottcassidy2000/math/blob/50a1002da2e99d7559698bdec9317bf15de5b643/research/project04-rank-two-fixed-bank-unbounded-at-one-residue-line.md) uses
```
B(a,b)=a+bX+Σ_(j=2)^L π^v_j (b−π^(j−1)a)X^j,
v_2=0,  v_(j+1)=v_j+j.
```
For s=j−1 with 2≤j<L, the first high-block Smith exponent is v_j. The smallest nonzero 2×2 minor comes from rows j and j+1: its valuation is v_j+v_(j+1)+j−1. All later pairs have larger valuation since the smaller index controls the valuation of the difference of their slopes. So the strongest requirement is
```
b/a ≡ π^(j−1) mod π^(2j−1).
```
For the top row it is the exact slope b/a=π^(L−1). These L−1 requirements are disjoint in the same residue class. The cutoff s=0 adds only b≡0 mod π: the two first high rows b and b−πa give Smith exponents 0,1. This loose cylinder already contains every demanded center. It follows that the same L-read menu from the listed tests is actually sharp for **all cutoffs and all precisions**: take the L−1 slope centers and (0,1).

**Archive routes.** The atlas's [homogeneous Smith degrees](https://github.com/eliottcassidy2000/abstract-structures/commit/d9753c1a36cc4c140d3de92a4d18994f4a42af70) motivate keeping the degree mark. The [rotating Smith clock](https://github.com/eliottcassidy2000/math/commit/f42517e14e2eb2fadfde298bc4d5c2ebe6d0f33d) suggests the cylinder tree, but here the target is a simultaneous menu rather than switching cost. The independently ordered [fresh prime-label budget](https://github.com/eliottcassidy2000/math/blob/ad53cabde311c644af23e1f3b33ff5cea3611c88/research/gilbreath_288_mod192_multiple_lies_and_fresh_retention.md) suggests removing demands already implied by more restrictive marks. None gives an absolute shtuka or a rebuilt Lean declaration.
