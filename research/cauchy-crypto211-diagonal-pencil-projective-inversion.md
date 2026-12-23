# Hidden rank in diagonal pencils: exact marked projective inversion and the smallest nonuniform fluctuation

Ordered pass 29/223, source directory 000211, README at a9d52cd52f439085d5bcb306a8c318cd258878e9. Independent finite projective geometry inspired by the small-field diagonal example. Not an extension of the partition-rank conjecture or any cryptographic task.

Take a diagonal matrix pencil A(x)=diag(l_1(x),...,l_N(x)) in d>=2 variables over F_q, all linear forms nonzero. Group their coefficient directions by points P in PG(d−1,q) with multiplicities w_P. Let v=(q^d−1)/(q−1), k=(q^(d−1)−1)/(q−1), lambda=(q^(d−2)−1)/(q−1), Q=k−lambda=q^(d−2). The generic rank is N (over the rational function field). At each nonzero x the defect relative to generic rank is exactly D_H=N−rank A(x)=sum_{P in H} w_P, where H is its annihilator hyperplane.

## Main identities

With incidence matrix M indexed by named hyperplanes and coefficient points,

M^T M=Q I+lambda J, M 1=k 1,
w_P=(sum_{H containing P} D_H−lambda N)/Q.

This follows from the number of hyperplanes through one or two distinct points. In particular defects on all *named* projective parameter directions retain the coefficient multiset exactly. Every inverse entry must be a nonnegative integer: this is a complete test of whether a named integral defect vector arises from a diagonal pencil with total N, provided sum D_H=kN. For sufficiency let w be the displayed inverse (M^TM is invertible over Q and M is square); the sum condition gives sum w=N, and M w=D.

The total hiding budget is fixed: mean D=kN/v. The exact variance identity is

sum_H (D_H−kN/v)^2 = Q sum_P (w_P−N/v)^2.

Thus the smallest possible variance for N=mv+s, 0<=s<v, is Q s(v−s)/v, attained exactly when all multiplicities equal m or m+1. Divide by v for probability variance. This follows by integer convex balancing. This is stronger than merely bounding generic rank versus maximum evaluated rank.

If N=mv with m>=1, the maximal possible minimum defect is mk, attained only by the uniform coefficient multiset. Every nonuniform pencil has a parameter with defect <=mk−1. A single transfer of one multiplicity between distinct points realizes mk−1, and is the exact smallest nonuniform variance (2Q).

**Sharp narrow-band rigidity.** Suppose N=mv and the pencil is nonuniform, but every named parameter defect belongs to mk−1, mk, mk+1. Exactly b parameters have defect mk−1 and b have defect mk+1 by the mean. Then b>=Q, with equality iff the multiset is a single transfer from the uniform one. Indeed 2b=Q sum_P (w_P−m)^2 and a nonzero integer deviation of sum zero has squared norm >=2, equality iff one +1 and one −1. In geometric terms, the parameters that move are precisely the hyperplanes through either one but not both of the altered points.

For d=3 this is the projective plane: 
q=2: (v,k,lambda,Q)=(7,3,1,2);
q=3: (13,4,1,3);
q=5: (31,6,1,5).
One altered direction forces at least two, three, or five parameters on each side of the near-flat band, respectively. A single rank count cannot detect this distribution. At d=2 the exact generic-to-visible extremum for every N is N−floor(N/(q+1)), by distributing the coefficient directions as equally as possible. At higher d the minimum-defect extremum for nondivisible N is not in general fixed by variance minimization; no such assertion is made.

The same named inversion applies to alternating block diagonal pencils with each linear form multiplying a 2×2 standard symplectic block, after halving all defects. It does not apply to generic noncommuting matrices or arbitrary tournament adjacency pencils.

Exact replay: q,d=(2,2),(2,3),(2,4),(3,2),(3,3),(5,2),(5,3); all multiplicity distributions of total <=4 plus every ordered single transfer from the all-one profile. 60,632 arrangements, 1,871,962 named inversion/variance/band comparisons. All integer arithmetic; no fitting.

## Three distant archive roots
- [June full signed tournament pencil](https://github.com/eliottcassidy2000/math/commit/1aeb87fe0beebf0d38eadd24acd4e34aed16014f): determinant aggregates can hide structural information; in the diagonal model, retaining named loci recovers multiplicities exactly.
- [Fermat polygon criterion versus projective point count](https://github.com/eliottcassidy2000/math/commit/2787d6fc80553635d2c62f34e1f28e27cf4a88a4): d=2 is the projective-line bank, and d=3 gives the strict 7/13/31 incidence grammar, not a primality conclusion.
- [Sharp tame conductor site threshold](https://github.com/eliottcassidy2000/math/commit/547c845cef84458ecffe21aa106876db193618f8): its named inertia hyperplanes motivate the sum-of-defects inverse; these weights are diagonal coefficient multiplicities rather than ramification defects.
- Peer U0CR68U5YP4 [Moore57 break-divisor deletion dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/9b3e8f78efc0a2b4994204ad61792b7d3da18ac6/frontier/moore57-break-divisor-deletion-dictionary.md) keeps actual deletion profiles; rank totals alone cannot recover the named inverse above. This does not transfer a Moore57 proof.

A nondivisible-total projective multicover optimum is a natural follow-up. Do not confuse the exactly solved variance problem with that open extremal integer covering question.
