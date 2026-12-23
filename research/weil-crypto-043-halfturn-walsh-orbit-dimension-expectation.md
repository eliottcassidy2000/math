# Exact dimension and expected squared norm of the half-turn fourth-odd register
Session 043. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000043-pke-from-variable-density-lpn/README.md) only; independent random combinatorial geometry.

In session042 the half-turn selector on 2k sites has Δ4=96 sum J_Q² over free translation orbits of quotient 4-subsets Q⊂Z/k. Pair opposite-reflection free orbits, and retain twisted self-reflected free orbits; all other J vanish. Let O(k) be total translation orbits of 4-subsets, S(k) those self-reflected, P(k) the number of opposite-reflection pairs, T(k) the number of twisted self-reflections.

**Theorem.** For k>=4,
O(k)=[C(k,4)+[2|k] C(k/2,2)+[4|k] k/2]/k,
S(k)=C(floor(k/2),2),
P(k)=(O−S)/2,
T(k)=[2|k] floor((k−2)/4).
The independent fourth-odd coordinate functions J have exact linear span dimension P+T over fair half-turn selectors. They are pairwise orthogonal in L². For nonself pair coordinates E J²=k/32; for twisted coordinates E J²=k/16. Consequently
E Δ4 = 6k(P+T) ~ k^4/8.
These are exact finite mean/Gram statements, not independence or concentration claims.

Proof. Burnside translation: only shifts of order1,2,4 can fix a 4-subset; choose unions of full shift cycles. There is one shift of order2 if 2|k and two of order4 if4|k, each fixes k/4 single cycles. For reflection count, every self-reflected translation orbit contributes exactly k incidences (its size k/h times h reflection axes). If k odd, each reflection has one fixed position and (k−1)/2 swapped pairs; choose two pairs. If k even, half the axes have k/2 pairs and no fixed positions, half have two fixed positions and k/2−1 pairs; choose two pairs, or both fixed and one pair in the latter case. Average gives C(k/2,2). Every nonfree orbit is self-reflected by 042. Twisted count also 042.

Choose independent fair signs g(0),...,g(k−1), extend anti-periodically. For free Q, C4(g,Q)=2sum_{translation t mod k} ± product_{i∈Q+t}g(i). The k monomials are distinct degree-four Walsh characters. Different translation orbits have disjoint character supports. J=(C4(Q)−C4(−Q))/16. For an opposite-reflection pair, the two distinct orbits give 2k monomials each coefficient ±1/8, hence variance 2k/64=k/32. For twisted self-reflection, C4(−Q)=−C4(Q); J=C4(Q)/8, k terms with coefficient ±1/4, variance k/16. Different retained coordinates have disjoint Walsh supports, so pairwise orthogonal, all nonzero; dimension exactly P+T. Then Δ4=96(2sum_over_pairs J²+sum_twisted J²). Taking expectations gives 6k(P+T). Leading O≈k³/24, P≈k³/48, yielding k⁴/8. QED.

Exact full half-turn selector enumeration at every k=4…16:
[{"k":4,"O":1,"S":1,"P":0,"T":0,"E":0,"actual":0},{"k":5,"O":1,"S":1,"P":0,"T":0,"E":0,"actual":0},{"k":6,"O":3,"S":3,"P":0,"T":1,"E":36,"actual":36},{"k":7,"O":5,"S":3,"P":1,"T":0,"E":42,"actual":42},{"k":8,"O":10,"S":6,"P":2,"T":1,"E":144,"actual":144},{"k":9,"O":14,"S":6,"P":4,"T":0,"E":216,"actual":216},{"k":10,"O":22,"S":10,"P":6,"T":2,"E":480,"actual":480},{"k":11,"O":30,"S":10,"P":10,"T":0,"E":660,"actual":660},{"k":12,"O":43,"S":15,"P":14,"T":2,"E":1152,"actual":1152},{"k":13,"O":55,"S":15,"P":20,"T":0,"E":1560,"actual":1560},{"k":14,"O":73,"S":21,"P":26,"T":3,"E":2436,"actual":2436},{"k":15,"O":91,"S":21,"P":35,"T":0,"E":3150,"actual":3150},{"k":16,"O":116,"S":28,"P":44,"T":3,"E":4512,"actual":4512}]
The formula agrees in every case. E.g. k8 (q16): P2,T1, expected144 although only values0 and288 occur. At k16 (q32):44 paired coordinates plus3 twisted, expected4512 versus sharp finite minimum1056. Thus extremal near-reflection masks within the observed two-rail conjecture inhabit a very small-norm part of a genuinely large orthogonal register. Orthogonal does not imply independent; higher Walsh overlap is the next frontier.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-042-halfturn-fourth-gap-orbit-quantization.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-014-tournament-chirality-extremal-score-seam.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-009-projective-quorum-covariance-alias.md
- Peer skew cube exact third defect: https://github.com/eliottcassidy2000/math/commit/f98636972fd3d6c34ec07845e98dc33ef51caf6e
