# Sparse compatible gcds give a mixed-cover equivalence for Haar tails

**Status: PROVED.** This complements the [deterministic sparse-gcd certificate](erdos25_conditioned_sparse_gcd_faces_erdos_20261210.md). It gives a converse for *cheap Haar tail covering*, not a converse for logarithmic density in unrestricted Erdős #25. The rank of a modulus is not bounded.

Consider a family of profinite residue cylinders E_i=[a_i]_(m_i). A divisor face of E_i is a cylinder [a_i]_d with d dividing m_i; it contains E_i and has cost 1/d. Let C be the infimum total cost of choosing divisor faces so that each E_i is contained in one chosen face. Suppose each i sees at most K distinct gcd values gcd(m_i,m_j) with compatible cylinders, including j=i. Then
`C/(C+K^2) <= Haar(union E_i) <= C.`

## Exact overlap faces are sufficient

For a finite family give each i a face list: its own cylinder, and for every compatible j with gcd d>1, the common face [a_i]_d=[a_j]_d. The list size is at most K. Use one capacity 1/d per labelled face of modulus d, but charge only the rules that list that face. Assign each rule a greedy weight y_i until one of its listed face capacities saturates. Saturated faces cover, and summing their capacities gives C<=K Y, where Y=sum_i y_i. This is the smaller incidence system; it is not necessary to charge a face to every cylinder that happens to be contained in it.

Let Z=sum_i m_i y_i 1_(E_i), with mean Y. Incompatible pairs have nonpositive covariance. A compatible pair of gcd d has normalized covariance d-1; for d=1 it is zero. Charge that pair only to its own exact common face, which is on both lists. If Y_F is the sum of weights assigned to face F of modulus d_F, then
`Var Z <= sum_F (d_F-1) Y_F^2 <= sum_F Y_F <= K Y,`
using Y_F<=1/d_F. This includes diagonal pairs through their own faces. Cauchy–Schwarz now gives the lower bound; a union bound gives the upper. Finite exhaustion and compactness of binary cover choices extend it to countable families, since every cylinder has finitely many divisor faces. In contrast to the [bounded-rank packet proof](riemann_mixed_haar_covers_bounded_rank_20261210.md), this estimate charges actual compatible overlaps, not every nonempty divisor of a large modulus.

For tails indexed after a growing finite prefix, Haar tail mass tends to zero iff the mixed cover costs tend to zero. Equivalently almost every profinite point lies in only finitely many cylinders. Infinite hits at a single point and merely positive mass of the union are different events.

## Cheap divisor covers also control arithmetic activation

This last implication needs no bound on K. Suppose the rule E_i is activated only for positive integers n>=m_i. If a face [b]_d covers that rule, every such hit also lies in [b]_d and has n>=d. With 0<=b<d, its harmonic weight through X is at most H_X/d, by writing n=b+kd, k>=1. Thus the normalized harmonic weight of an activated tail is at most the total cost of any divisor cover of that tail, uniformly in X.

In particular if the tail has arbitrarily small cover cost, finite prefixes approximate the full activated logarithmic density, and their densities increase to the full Haar union mass. Under the sparse compatible gcd hypothesis, almost surely finitely many profinite hits therefore implies this uniform activated-tail bound. The linked deterministic proof is stronger on existence of logarithmic density: it does not require profinitely finite hits. Nothing here says finite hits are necessary for density, or resolves the unrestricted activated problem.
