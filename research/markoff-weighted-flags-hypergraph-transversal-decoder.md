# Mixed weighted flags with no common variable: a transversal decoder

**Proved for an augmented affine-count oracle.** For any finite field with q elements consider F(y)=D(y)−M(y)=1, with a diagonal part D and a sum M of nonconstant mixed monomials, possibly with no variable common to all of them. The available operations are to turn off the whole mixed part and to query either linear-dummy augmentation:
```
D(y)+z=1,       D(y)−M(y)z^(q−1)+z=1.
```
Treat the monomial supports as a hypergraph on the n coordinates. If a known transversal has size τ≥2, the whole original support profile follows from all original weighted flags plus **n−1+τ additional scalar reads**. Only the transversal, not the powers of any monomial, is needed to choose the order. For τ=1, use [Hardy's n−1-read theorem](https://github.com/eliottcassidy2000/math/blob/3aa3d1f99f7743ff497a09d77c2aa1ca13e95f32/research/hardy-markoff-nonzero-gate-mixed-flag-decoder.md). This extends that theorem and the [weighted-flag kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/578c82d5163333e7def6d939caed47fe3294ca1a/abstract-concepts/markoff-hurwitz-weighted-flag-kernel-and-mixed-radix.md). It is not a new unaugmented oracle or an algorithm for finding field roots.

## What the two insertions read

Place the transversal last, and put h=n−τ. Let U_i and D_i count the roots with support exactly the first i named coordinates on the original and diagonal boards, respectively. Thus U_0=D_0=0 and U_i=D_i through i=h: every mixed monomial still has a zero factor there. Let W,V be the original and diagonal weighted flags in this order. Let W_j,V_j be their respective augmented flags with z inserted after j original coordinates, for 0≤j≤n. Here W_j uses the gated mixed board.

At nonzero z the gate is one. In a support S∪{z}, the unique prospective z=1−F(y) is nonzero for exactly (q−1)^|S|−U(S) choices of the entries of y. At zero z the mixed board reduces to the diagonal board, regardless of S. Comparing neighboring insertion positions changes just one prefix, so for 1≤j≤n,
```
W_(j−1)−W_j=q^(n−j)[(q−1)^(j−1)−U_(j−1)−D_j],
V_(j−1)−V_j=q^(n−j)[(q−1)^(j−1)−D_(j−1)−D_j].
```
These identities include j=n: the changed prefix is then proper in the augmented dimension and has weight one. Also W_0=q^n−W and V_0=q^n−V by summing the complementary prefix reads. The positive power q−1 is the only exponent introduced.

## The handoff after the last uncontaminated prefix

1. Query W_1,…,W_h. Since D_j=U_j on these prefixes, recover U_1,…,U_h and D_1,…,D_h. If h=0 this is an empty read.
2. Query V once. Calculate V_h without a query by starting with V_0=q^n−V and using the second differences above through h, where those values are known. Read V_(h+1),…,V_(n−1) to get D_(h+1),…,D_(n−1). Then V itself gives D_n after subtracting the weighted proper prefixes.
3. Compute W_(h+1) from W_h, U_h and D_(h+1), without another read. Now read W_(h+2),…,W_n and use the first identity to recover U_(h+1),…,U_(n−1) from the known D_j. The original W gives U_n.

The mixed reads number h+(n−h−1)=n−1; the diagonal reads number 1+(n−1−h)=τ. To lift from one anchor at each rank to the whole profile, use adjacent swaps in the original orders: only the swapped prefix changes. The Johnson graph at each rank is connected.

Without the diagonal repair one cannot treat the first identity as U_(j−1)+U_j: it couples an original count to a diagonal count. For example over F_3, F=y_1+y_2+y_3+y_4−y_1y_3−y_2y_4 has two disjoint mixed supports. On support {1,3} its exact-support count at target 1 is 3, whereas the diagonal count is 1. The zero-gate probe really sees the latter. Direct enumeration of original and diagonal support profiles and replay of the decoder checked 144 boards over q=2,3,5,7 in dimensions 3,4,5. The switching of a whole part and the named support order are supplied by the oracle; no polynomial standard-form claim is made.
