# Exact rational Frobenius trace-erasure ranks on folded divisor cubes

This extends the [one-prime-chain result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d89de2c39f4f663a202c66b090b0ee7ca73a10ee/sources/artin-rational-prime-chain-erasure-exact-rank.md) and [single-erasure threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/47795063c976c53fce61e46df5ab733ea1b75fc6/sources/artin-one-missing-trace-rational-and-exact-order-thresholds.md) from chains to large classes of branching divisor sets. Finite-order rational factors only. No assertion about nonrational characters, integral conjugacy, Artin holomorphy or a global shtuka height.

For E a subset of the divisors of m, let D_m(E) be the shortest nonzero virtual rational character supported on E in the *trace register*, measured in the cyclotomic coefficient norm `∥x∥ = Σ_(e|m) φ(e)|x_e|`. The value for the empty set is infinity. Recall that the rational irreducibles V_e of C_m have dimension φ(e), with trace at exponent t given by the Ramanujan sum c_e(t). The divisor trace matrix is invertible over Q: the permutation characters of transitive cycles of size e have trace e times the indicator of e dividing t and expand as Σ_(f|e) V_f. Thus each nonempty erasure set has a finite D. If m is not erased, the least equal rank of distinct factors is D_m(E)/2: the positive and negative cyclotomic parts of a shortest character attain this; common summands cannot reduce the rank. We do not impose exact order m on either factor.

## Three exact folds

Write m=qM, q prime and q not dividing M. Let A be the allowed trace-support set on the exponents t|M and B the allowed set on the exponents qt for t|M. Then:

| Relation | Exact D_m(E) |
| --- | --- |
| A ⊆ B | min(D_M(A), q D_M(B)) |
| B ⊆ A | min(D_M(B), 2(q−1) D_M(A)) |
| A ∩ B empty | min(q D_M(B), 2(q−1) D_M(A)) |

To prove this, compare the *same* two signed cyclotomic rows u,v (coordinates at e and qe for e|M). Their weighted norm is N=∥u∥+(q−1)∥v∥. The divisor trace matrix of M sees a=u−v on A and b=u+(q−1)v on B. Indeed c_q(t)=−1 and c_q(qt)=q−1, and multiplication by q permutes the primitive e-th roots for e|M. Their difference b−a=qv is literal divisibility of each coefficient, not two independent changes of basis. Both ∥a∥ and ∥b∥ are at most N.

If A⊆B and a is nonzero, N≥D_M(A). That cost is attained by taking v=0 and u shortest on A. If a=0, u=v and v lies on B, with norm q∥v∥ (and any shortest v on B works). If B⊆A, use b in place of a: b≠0 costs at least D_M(B), attained with v=0; b=0 implies u=−(q−1)v and costs 2(q−1)∥v∥ for v on A.

If A and B are disjoint, the read vectors of a and b are congruent mod q. Since the supports do not intersect, both read vectors are zero mod q. The divisor trace matrix of M is invertible mod q: its permutation-basis form is triangular with diagonal e|M, and the permutation-to-cyclotomic change is integral unit triangular. Hence a,b both have all coordinates divisible by q. Any b≠0 already costs at least q D_M(B), and this bound is attained with a=0. If b=0 the cost is exactly the other pure branch shown in the table. These statements use D for the subsidiary slices even when a slice includes its local dimension read; only the original rank read is designated trusted.

## Closed formula for a unate cube

Let m=M Q with Q squarefree and coprime to M. Split every divisor as t times the product indexed by S⊆P, where P is the prime set of Q. Give every q∈P its direction, down or up, shared across the entire bank. The allowed erased sets are closed under removing a down-prime and adding an up-prime, whenever t and all other primes are held fixed. Write E_S for the residual set of t's at S. Then
```
D_m(E) = min over S [
   D_M(E_S)
   × product of 2(q−1) for down-primes q absent from S
   × product of q for up-primes q present in S
].
```
Each fold preserves the directions of remaining coordinates. Induction proves the formula and constructs a witness by taking a common row, repeated row, or the opposite weighted row at each step. For M=1 a nonempty residual set has D_1=1. In a purely downward squarefree cube, only maximal erased divisors need be scanned. The formula also works over a prime-power core with the existing exact chain cost whenever each core fiber is a single marked prime chain. More generally the three-fold rule computes D recursively for non-unate banks too, as long as the chosen splits always have nested or disjoint trace sets, or reduce to previously solved cores.

## Examples and boundary

* Order dividing 30, erase exactly `{1,2,3,5,6,10}`. The maximal erased divisors are 6 and 10, which cost norms 8 and 4, so the first ambiguous rank is **2**, attained by `2V_1` versus `V_3`. They agree at every exponent divisible by 3. Even erasing just the single trace at 10 costs rank 20. The union opens a cheaper trade than any of its individual erasures.
* Order dividing 30, erase exactly `{1,3,10}`. The 2-fold is disjoint: A={1,3}, B={5} over divisor order 15. Their minimum norms are 8 and 20, so the exact rank is **8**. One witness is `4V_1+V_10` versus `V_5+4V_2` (change the overall sign if desired). Both examples were also checked by complete enumeration of signed multiplicity vectors up to weighted norms 4 and 16 respectively, with dimension zero enforced.
* If A and B cross and overlap, a mod-q shadow can be carried on A∩B. The argument that all coordinates are multiples of q no longer applies. Keeping that residue is the next gluing datum; replacing it by two independent one-row optima has not been justified.
