# Exact cyclic-carry saturation of digit-box Frobenius products

Circular pass 32/223. [Source 203](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000203-tanner-codes-constant-rate): read intro, twist idea, rate series and products-of-twists appendix. Independent local polynomial-code theorem; no assertion about the source's long Tanner code rate.

Let q=p^m. On F_q, consider the monomial evaluation code whose exponents have each base-p digit independently between 0 and a_i≤p−1. Different factors can have different boxes and arbitrary Frobenius shifts. Twisting coordinates by p^j rotates the exponent digits modulo q−1, with exponent0 and exponentq−1 retained as distinct (the latter vanishes at zero). Let c_i be the sum of the allowed digit maxima from all rotated factor boxes at position i. Product monomial exponents are ordinary sums Σ_i b_i p^i, 0≤b_i≤c_i, then reduced modulo q−1 for positive exponents into {1,...,q−1}, while zero stays zero.

**Theorem.** The Schur product spans ALL F_q-valued functions on F_q iff
```
min_(cyclic rotations j) Σ_i c_i p^((i+j) mod m) ≥ q−1.
```
This is an exact saturation test for arbitrary independent digit boxes, not just two uniform half-field charts. If the minimum V is <q−1, minimum Hamming distance of the product is at least q−V.

Proof:
1. Full span requires that exponent q−1 be attainable, since the q monomials x^0,...,x^(q−1) form a basis of functions. In every rotated picture the selected positive multiple of q−1 must still have positive numerical value at least q−1. All rotated totals therefore meet the inequality. Conversely rotate to a minimum total V and denote its low-i prefix sum by S_i. Rotating these i lowest digits to the top changes the total to (V+(q−1)S_i)/p^i. By minimality it is ≥V, so S_i≥(p^i−1)V/(q−1)≥p^i−1 if V≥q−1.
2. Treat the c_i copies of p^i as individual coins, with subset use independently allowed. The prefix inequalities give the standard complete coin-sequence induction: each next denomination is at most one plus the sum of previous smaller denominations. Thus every integer in [0,V] is representable. In particular all q ordinary exponents 0,...,q−1 occur in this rotated product. Rotating back is a coordinate Frobenius automorphism preserving full span. 
3. When V<q−1, the minimum rotated product has polynomial degree ≤V, with equality for the monomial using every digit. The root bound gives distance≥q−V; rotations preserve Hamming weight. This also re-proves necessity and avoids any assumptions about carries beyond integer arithmetic.

Fixed h=p^a, q=h^s, all s twist cutoffs equal Ah^(s−1) (degrees strictly BELOW this). Their same-vector intersection is exactly the base-h digit box 0≤digit<A, because each rotation must satisfy the leading digit bound. It has dimension A^s and exact distance q−(A−1)(q−1)/(h−1): the maximal degree yields the lower bound, and a product of A−1 distinct nonzero norm-fiber factors attains it. For r unshifted Schur powers, the exact product is the same box with digit bound min(r(A−1),h−1), full as soon as r(A−1)≥h−1. Before that, digit sums have no carries; every admissible digit sum can be split among r factors. This provides exact full-span and distance across every order for the peer's 2-chart intersection and extends directly to s charts. For arbitrary shifts at the base-p level, the cyclic minimum theorem gives the sharp saturation threshold even when overlaps cause carries; e.g. in F₈ three copies of the lowest binary digit, with no other occupied digits, do not saturate because the minimum total is3<7, but seven copies do.

Computational check: base2, m=2…7, every capacity vector c∈{0,1,2,3}^m (21,840 cases) checked by direct subset-sum for existence of a positive multiple of 2^m−1. No counterexample. The proof works for all p,m and capacities.

Archive:
- [collatz-alternating-square-sum-root-valuation-chain.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-alternating-square-sum-root-valuation-chain.md)
- [bounded-integer-lift-of-residue-paths.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md)
- [active-tree-unit-residual-forces-low-level-repeat.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/active-tree-unit-residual-forces-low-level-repeat.md)
Alternating square exits: opposite directions and sign carry require retaining the shifted clock, not just the aggregate degree. Bounded integer lift: the cyclic minimum fixes the actual representative and recovers the short prefix inequalities. Hall unit residual: every missing low level has to be supported by a predecessor; here the exact prefix condition gives the same budget without a relaxation. Peer [two-chart Reed–Solomon intersection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/abelian-frobenius-character-path-gluing.md) and the 203 thread's Ferrers digit-transpose theorem motivate the product step. The source's uniform commutator expansion addresses a different global obstacle.
