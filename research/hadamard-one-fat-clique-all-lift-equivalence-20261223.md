# Exact all-lift equivalence for one nonbinary clique, and the normalized horizon

Euler's improved horizon at excess m−2 (seminar 1798034238.683019) identifies a new algebraic quotient. The universal factor is prod_v (1+a_v); after dividing, the residual is a product of exactly m−2 linear factors. Here is the exact graph information this entire infinite lift census retains when the base has at most one nonbinary clique.

For a sharp base H on m>=2 words, put b_B=|B|, e_v=t_v−1>=0 (number of incident clique blocks minus one), s_v=1+a_v. The residual R=K/prod s_v is
 R_H(s)=prod_v s_v^e_v prod_{B:b_B>=3} (sum_{v in B}s_v−(b_B−1))^(b_B−2).
The ordinary binary edges have disappeared completely except through the e_v's. Thus every rewiring of binary edges preserving the fat-clique incidence hypergraph and the e_v's (and preserving sharpness) has identical ALL future alphabet-lift counts. The complete invariant is Sym R_H; Euler's m−2 horizon follows immediately from total polynomial degree m−2 and finite Newton interpolation, because the removed factor is known on each slot pattern.

## General recoverable pieces

1. Putting all a_v=t (all s_v=1+t), Sym R=R gives
 (1+t)^(sum e_v) prod_{B:b>=3}(1+b t)^(b−2).
Unique factorization over Q reads the number of nonbinary blocks of every size b from the multiplicity of root −1/b divided by b−2. The total number of binary blocks is then fixed by sum_B(b−1)=m−1. This works even if fat blocks overlap.
2. The lowest homogeneous part in variables s (not a) is a nonzero known constant times Sym prod_v s_v^e_v, since every fat block has nonzero constant −(b−1). Its monomial orbit recovers the multiset of e_v exactly. By the one-slot specialization a=(t,0,...,0) we additionally recover the ordinary degree multiset (as earlier).
3. The next homogeneous part, divided by the same nonzero constant, is
 −Sym [(prod s_v^e_v) sum_v s_v · sum_{B containing v,b>=3}(b−2)/(b−1)].
Thus for every exponent class e=k it recovers the total weighted fat incidence sum of the vertices with that e. Indeed incrementing a multiset of exponents at k to k+1 gives distinct monomial-orbit signatures for distinct k; symmetrization preserves the coefficient sum at each signature. This reads a genuine mixed register before any arbitrary binary-edge reconstruction.

## Complete classification with exactly one fat block

Suppose there is exactly one nonbinary clique B of size b>=3. Then ALL lift profiles are equivalent if and only if the bases have the same b, the same multiset of e_v, and the same multiset of e_v on the b vertices of B. Necessity follows from items 1–3: each fat incidence weight is the fixed nonzero (b−2)/(b−1), so the class sums give exactly the count of vertices of exponent k in B. Sufficiency is literal: match the vertices within and outside B by their exponent classes; the unsymmetrized residual polynomials become identical. No binary adjacency is needed. This works for arbitrary fat-clique size and arbitrary binary attachments. The purely binary case is its b-absent analogue, retaining just the degree multiset.

The earlier 492/510 ternary lift example has the SAME ordinary degrees and one triangle but DIFFERENT e-multisets on that triangle: in one the triangle receives two binary branches, in the other one. It separates precisely the marked fat block's attachment register. Conversely even knowledge of every appended alphabet bank cannot recover the shapes of binary branches if these incidence marks match.

## Archive translation

- [Fixed-fiber ledger and signed forest wires](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger): retain effective marks per component rather than entire physical shape; here the sufficient marked data and the exact quotient are explicit.
- [Divisor symmetry and unit quotient](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/divisor-symmetry-unit-quotient): stripping the universal factor gives a shorter finite degree horizon, while factoring the one-variable specialization detects the multiplicities of every fat clique size.
- [Hidden mixed directions, five-ray partitions](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction): switch from a=0 to s=0 to expose the lowest homogeneous monomial orbit, then the next degree isolates the anchored fat incidence; neither is a new unrelated conjecture.

The all-order transform and inverse are in [previous proof](https://github.com/eliottcassidy2000/math/commit/8378b30829f891c6ca2699a23aa82d960e08a464). This classification concerns canonical sharp forest supports. It does not identify arbitrary unrooted tournament isomorphism types or establish absolute shtukas.
