# Project 11: one fewer tower squaring at the tangent height gate

Scope: numerical strengthening of a source-pinned intermediate step, not a Lean rebuild, a replacement for the imported gate, or a reconstruction of an absolute shtuka.

## Original declaration ledger

- [Original P.M88603, lines 398–432](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M88603.lean#L398-L432): w039822 proves the final height reduction, sets D=2^(2^L), l=100k(K+1)^2(2L+5K+41), g=K(D+1)^K+(D+1), G=(w522146(2^(l+1))) iterated 9^8 times, E=G(g), and W=L+K+l+5+2·9^8(l+5). The imported growth condition implies D≤g≤E≤2^(2^W), and the source uses W+2≤w289288(K,k,L).
- [Original coefficient height read, lines 323–335](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M88603.lean#L323-L335): v050269 bounds the height of the one generic coefficient vector whose coordinates are indexed by the disjoint union of the polynomial supports. This is not a lift of independently rounded local coefficient vectors.
- [Original call and return, lines 441–476](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M88603.lean#L441-L476): w380577 supplies (m(E+1)^s+2)^E times the generic coefficient height ≤J. The gate at the unchanged parameters then returns the small-height relation on the selected coordinates at height J/(m(E+1)^s+1), and the rescaling implication converts this relation without changing E.
- [Original import](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M40789.lean#L191-L202) and [consumer](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M17929.lean#L16-L22): w247201 and the iterated tangent-gate family are inputs in w455043; w520494 uses w039822 as a reduction step. [Reading edition #1051](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/7fb62958d2784cbdb93c132afc7f06ac83475960) explains the original assembly; [pinned readable code](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/42c14b6b850563f3ebbe22978c8aaa9965999cd9/Edition/P/ExplicitBounds/G/GenericSystemTowerArithmetic.lean#L406-L487).

## Numerical lemma

Set q=2^W and U=2^q. The literal scalar bound needed by the published assembly admits

```
(m(E+1)^s+2)^E · (2+gD) ≤ (m+2)^[E(1+s(q+1))+2q+1]
                        ≤ (m+2)^(U²).
```

For the first inequality, m(E+1)^s+2 ≤ (m+2)(E+1)^s, and E+1≤2^(q+1)≤(m+2)^(q+1). Also 2+gD≤2+U²≤2^(2q+1)≤(m+2)^(2q+1). For the second, W≥5, s≤K≤W≤q, and 2q+1≤U. Thus the exponent is at most U·(2+q(q+1))≤U². For q≥8 the last comparison follows from 2+q(q+1)≤2^q: check q=8 and note that the quadratic grows by a factor below two at each increment.

Consequently the incoming height threshold for this call can be J≥(m+2)^(2^(2^(W+1))) log X, with output relation degree bounded by U, not U². Neither the size gate, input generic system, nor the rescaling map changes. This removes one squaring from the tower envelope W+2 used in the source proof even before the additional global slack in w289288. It is sharp **as a whole-level improvement from this envelope alone**: if m=s=1 and E=U, then already (U+3)^U>3^U, so W cannot replace W+1 uniformly under mere bounds. This artificial endpoint is not claimed to occur for the actual growth function.

For a specific input an even smaller exact numerical entry check is J≥(m(E+1)^s+2)^E Hρ, where Hρ is the original one-plus-sum of the generic coefficient heights. In particular v050269 allows replacing (2+gD)log X by 1+|SupportIndex(ρ)|D log X *for that scalar check*, without touching the separate g used by the growth and tangent generators. Thus sparse coefficient height and the size of the gate are distinct knobs: sparse support does not justify changing G(g), and a smaller verified envelope for J supplies no geometric or Frobenius transport.

Checked by direct integer inequalities and original declaration inspection; the global downstream theorem and Lean elaboration were not modified or rerun.

[Absolute-shtuka ledger copy](https://github.com/eliottcassidy2000/absolute-shtuka/blob/001fdb45c83d3084a9f856b2c9d5434b35c90875/research/heraclitus_project11_tangent_height_one_tower_squaring.md).
