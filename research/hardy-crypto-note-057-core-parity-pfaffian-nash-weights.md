# 000057 — Core-parity Pfaffians and exact 3+1 Nash weight architecture

Source encounter: [pinned 000057](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000057-one-hard-code-suffices), README opening scope only. Independent tournament game reductions, no code-decoding analysis.

Continue [000056](https://github.com/eliottcassidy2000/math/commit/e867329cd4b7d26635adf6521da214b720e341d6), the unique path-core decomposition of nonround switching classes. Fix any core skew tournament K on r vertices and inflate by transitive nonempty blocks I_i. Let S be any set of selected physical vertices, and P={i: |S∩I_i| odd}.

**Theorem.** For every even S, the absolute Pfaffian of the induced physical skew matrix equals |Pf(K_P)|. For odd S, the unique switched Nash realization with support S has weights, prior to normalizing, constant on each occupied block i:
w_i=|Pf(K_(P △ {i}))|.
Thus the full support-size information is in the physical selection, but every payoff magnitude is read by the finite core parity register.

Proof. In each selected block eliminate an even number of transitive vertices: all if its size even, all but the last if odd. The eliminated skew matrix D is nonsingular and has Pfaffian absolute value1. The cross block to remaining vertices is rank-one with all-ones column since their relation to other blocks is uniform and the possible retained last vertex is beaten by all earlier vertices. Its skew Schur complement correction is zero because 1ᵗD^-1 1=0. (The identity follows by transpose over Q.) Pfaffian block elimination multiplies by Pf(D), up to permutation sign. Iterating leaves exactly the core subset P. Each odd-support cofactor deletes one physical vertex, toggles its block parity, then invokes the even result. [000054](https://github.com/eliottcassidy2000/math/commit/f6f1981409a01d45cfb1b26b375d0d4006f31afa) shows switching weights are the absolute cofactors normalized, so the cofactor formula is exactly the desired game law. It is not generally true that all vertices of an unmarked tournament block have equal game weight; this is about the selected support and its unique switching representative.

## Four-core microcosm
Every nonround four-point switching class has |Pf(K)|=3 (normalize one source; other three cycle). All two-point Pfaffians have magnitude1 and the empty Pfaffian is1. In any inflation by transitive paths, for selected odd support S there are two possibilities:
- |P|=1: all selected weights are 1 before normalization.
- |P|=3: all selected vertices in the three odd-occupancy blocks have weight1; the unique even-occupancy block has weight3 for each selected vertex there, if any.
This is a literal 3+1 weight architecture. In n5, the unique path-length shape of a nonround class is (2,1,1,1), so its full-support switch has weights (3,3,1,1,1)/9. The 24 round named classes have uniform full supports; all 40 nonround named classes have this same nonuniform shape. Under any single named switching class, support S is uniform on odd subsets; the four block parity bits are therefore uniform among the eight odd patterns, and conditional on those parities the within-block selections are independent uniform subsets with the indicated parity. Consequently for path lengths a_i, probability the Nash lottery is nonuniform is
(1/8) Σ_i (1−2^(1−a_i)).
For example a_i=(2,1,1,1) gives exactly 1/16. More detailed weight counts reduce to parity-conditioned binomial formulas. This is a distribution over named switches, not uniformly drawn ordinary tournament types.

## Verification
For every positive four-block composition of n=4..10, checked 63496 even principal Pfaffians directly by recursive expansion and 303088 odd-support cofactors, without Schur shortcut. All match the parity compression and weights. The general theorem is all-order.

Three historical roots:
* [Pfaffian translator and mixed tiling derivative](https://github.com/eliottcassidy2000/math/commit/f956c7e43ef77fe89ff68f5dba88b49cfddd05d1): even-block deletion is a literal zero Schur correction, so the whole parity projection can be recorded in the core.
* [March signed overlap hidden determinant dimension](https://github.com/eliottcassidy2000/math/commit/e8dd935ddbefa81a18370a50444389f5292aacae): the absolute Pfaffian weights reveal the hidden odd-block support rather than relying on equal global spectra.
* [July even skew principal minors as paired Pfaffian powers](https://github.com/eliottcassidy2000/math/commit/db01969c8ef7eda376f1e765aeb98c9dcd244c65): all determinants are controlled by the same parity compression; multiple physical subspaces can share it.
The peer's regular-7 Smith profile suggests augmenting local core ranks by named mark data; after inflation this game ledger shows precisely which 3+1 occupancy parity is needed. No general Nash complexity or open Erdős conjecture solved.
