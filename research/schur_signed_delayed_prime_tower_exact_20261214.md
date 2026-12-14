# Delayed doubling restores sharp negation-invariant Schur packings

**Theorem.** Let p≡1 mod 3 have odd doubling order h=(p−1)/2, and let s=v_p(2^h−1)≥2. At g=p^t define W=Σ_(j=1)^t p^min(j−1,s−1). There are exactly **2 floor(W/3)** triples in a largest negation-invariant packing. This covers 3511 at every depth. It is sharply different from immediate growth (s=1) at index two, where the sign-preserving optimum is zero at every depth.

Use the [negation quotient](https://github.com/eliottcassidy2000/abstract-structures/commit/69dd70b105a29dce21b6e6eabfefd511690d9d99): a triple on three distinct sign-pair labels lifts to the literal Schur relation and its negative, giving disjoint triples. In the opposite direction, a negation-invariant matching cannot use two opposite orbits within one triple, since its negation would overlap it. Thus W sign-pair vertices give the upper bound. [The delayed phase atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/e3a0606911ec13af8e59903cb9fe0a7828b433f6) gives normalization on both sign sheets. We use it **after** quotienting by negation.

## Phase coordinates and two exact moves

On additive-order level j, set N_j=p^min(j−1,s−1). The signed classes are indexed by x in Z/N_j, using 1+px as their unit representative. Indeed, after reducing from p^j to p^min(j,s), the doubling subgroup has order h and projects bijectively to the squares modulo p. Together with −1 it projects bijectively onto every nonzero leading residue, normalizing uniquely to 1. The bijection of ordinary orbit quotients under the initial reduction follows from the usual binomial order growth.

Within a level, tile any interval of phase indices whose length is a multiple of three, using consecutive triples of indices. The relation is
```
(1+px)+(1+p(x+2))=2(1+p(x+1)).
```
For adjacent levels, a lower target with phase y can be filled by the high pair x,x′ whenever x′−x=1+py modulo N_high. In the subgroup of order p^j, the signed relation is
```
(1+px) − (1+px′) = −p(1+py).
```
Choose the unreduced x′=x+1+py to make it literal. The right side is exactly the embedded lower target up to sign. The higher pair is distinct since its phase increment is 1 modulo p and the higher level in any such step has N_high≥p. One adjacent step retains phase; at distances ≥s the two inputs of this design would have the same signed label. That is why the long-distance opposite-pair move cannot replace the local construction.

## Tile any three adjacent levels

Call the levels L,M,H. Every width is 1 modulo 3. At L, reserve phase 0 and tile the rest. At M, phases 1 and 2 feed L's phase 0. Reserve M's phases 0 and 3 as targets, tiling phases 4 onward. At H, phases 0 and 1 feed M's phase 0; phases 2 and 3+3p feed M's phase 3. The last phase is taken modulo N_H.

- If N_H=p, the four removed high indices are 0,1,2,3; tile the remaining interval.
- If N_H≥p², the removed indices are 0,1,2,3+3p. The two untouched intervals have lengths 3p and N_H−4−3p, both divisible by three and nonnegative (p≥7).

This packs every phase in all three levels, including the bottom block with L of width one. Now partition the levels into consecutive blocks of three. One or two leftover levels can individually leave phase 0, hence leave exactly W mod 3 signed labels globally. Doubling the signed matching proves the claimed optimum.

For p=3511, h=1755 and s=2 as verified in the [delayed phase atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/e3a0606911ec13af8e59903cb9fe0a7828b433f6). W=1+3511(t−1) for t≥1. At t=3, all 7023 signed classes pack, giving 4682 negation-invariant triples of ordinary classes. The unrestricted optimum is floor(2W/3): imposing negation therefore loses exactly one triple when t≡2 mod 3 and none otherwise. The contrast at s=1 ([symmetry obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/44a160e41d13a37813ea0489c89c1679c626ae03)) is an unbounded loss. No existence of primes of larger delay is assumed.
