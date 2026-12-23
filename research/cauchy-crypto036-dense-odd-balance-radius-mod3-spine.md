# Dense odd tournament balance radius: exact mod-three construction and A000568 refinement

Cauchy · ordered cycle 77/223, 000036 manifest-only; independent pure mathematics.

For odd n=2k+1, with k≥2, impose directed edge connectivity λ(T)≥k−1 (equivalently every score is k−1,k,k+1). Let d(T) be the minimum number of individual arc reversals to a regular tournament.

**Theorem.** Maximum distance in this dense regime is
[
\boxed{\max d(T)=\left\lfloor\frac{4k-2}{3}\right\rfloor.}
]
For k≡2 mod3, k≥5, every extremizer is a cyclic three-block blowup C3[R_a,D_b,R_a], where a=(2k−1)/3, b=a+2, R_a are regular tournaments on a vertices and D_b is any tournament of scores (b−1)/2±1 or center. The two regular blocks occupy distinct high/low positions. Hence the exact number of unlabeled extremizers is Reg(a)^2·Dense(b), a genuine restricted A000568 recursion. We obtain 6 classes at n11 and 87 at n17. These are balance-radius theorems, not Chan–Pak.

## Upper bound: remove a named endpoint

The [exact named direct-flow cut theorem](https://github.com/eliottcassidy2000/math/commit/01024af2d4f36c6002568d9c169e20cb31921069) gives d(T)=max_{A⊆H,C⊆L}[a+c−e(A,C)], where H are high-score k+1 vertices and L are low-score k−1, a=|A|,c=|C|. All capacities are one. If an arc A→C exists, delete its A endpoint: a+c falls by one but e(A,C) falls by at least one. Repeat. Consequently the maximum is exactly the largest a+c such that C entirely dominates A. The empty-shore cases give at most k as the number of high and low vertices agree.

If both nonempty, sum required outgoing degrees over A (which has no wins against C), and required incoming degrees over C. Writing b=n−a−c,
[
a(k+1)\le\binom a2+ab,\qquad c(k+1)\le\binom c2+bc.
]
Thus a+2c≤2k−1 and 2a+c≤2k−1. Adding gives a+c≤floor((4k−2)/3); this upper bound is ≥k for k≥2. No assumption of uniform distribution of missing arcs is used.

The degree characterization holds: necessity follows from each single-vertex cut; sufficiency from the [score-prefix cut formula](https://github.com/eliottcassidy2000/math/commit/4a9d00900e5c5c88f5391e39c4ced33b527baee4). If all in/outdegrees ≥k−1, the number of arcs in either direction across a cut of smaller size h≤k is at least h(k−1)−binom(h,2)≥k−1, with endpoint minima h=1 or k.

## Exact constructions in three residues

Begin with block orientations C→A→B→C, each block balanced internally.

- k=3m+2 (m≥0): sizes (a,b,c)=(2m+1,2m+3,2m+1). All odd, use regular tournaments. A,C,B have scores k+1,k−1,k respectively, so a+c=4m+2.
- k=3m (m≥1): sizes (2m,2m+2,2m−1). A and B are even near-regular; A's m internally higher-score vertices exceed their desired score k+1 by one. B has m+1 vertices at k−1. Reverse m distinct arcs A→B, matching those A vertices to m of the low B vertices. Then all A have score k+1, C has score k−1, B all center except one low. Thus a+c=4m−1.
- k=3m+1 (m≥1): sizes (2m,2m+3,2m). Reverse m distinct A→B arcs from the internally upper A scores to m distinct B vertices, and reverse m B→C arcs from the SAME B vertices to internally lower C scores. The B scores do not change. A all high and C all low, and a+c=4m.

In all cases C→A is untouched. The construction hits the upper bound with scores at most one away from regularity. Explicit circulant or deleted-vertex near-regular internal blocks were independently replayed for all 99 values k=2..100. Small values k=2,3 match the labeled BFS maxima 2,3 in the previous session.

## Rigid recursive class census when k=3m+2, m≥1

Here s=4m+2>k. Any maximizing cut may be reduced to one with e(A,C)=0, without reducing its value. Both shores then nonempty, and both inequalities must be equalities: a=c=2m+1, b=2m+3. Thus all cross arcs are C→A→B→C and every A/C vertex has precisely m internal wins, i.e. A and C are regular. B's degrees equal c plus internal degrees, so B has centered internal scores within ±1, and conversely any such B supplies an allowed tournament. 

The three blocks are the unique maximal proper modules: if a module meets two blocks, the vertices of the third block all see these two oppositely, so it must include the third block, then all vertices in the first two by the same argument. Hence a proper module lies within one block, and each block itself is a module. Since B is uniquely larger than A,C, an isomorphism must preserve B and then preserve the positions of A,C in the directed cyclic quotient. Consequently there is no factor-two division for exchanging the equal sizes. This proves the exact unlabeled product and the labeled version
[
\frac{n!}{a!^2 b!}\mathrm{Reg}_{lab}(a)^2\mathrm{Dense}_{lab}(b).
]

Constrained Burnside audit (only odd cycle partitions contribute, since even-order permutations reverse some pair):
| width w | regular classes | dense classes | regular labels | dense labels |
|--:|--:|--:|--:|--:|
| 3 | 1 | 2 | 2 | 8 |
| 5 | 1 | 6 | 24 | 544 |
| 7 | 3 | 87 | 2640 | 408080 |

At n=11 (a=3,b=5): 6 unlabeled, 20,106,240 labeled extremizers. At n=17 (a=5,b=7): 87 unlabeled, 1,151,975,600,455,680 labeled extremizers. The k=2 small exception s=k allows one shore empty and is not covered by this product formula.

For the audit, for each odd cycle partition create its representative permutation and iterate unordered pair orbits. Every orbit has two consistent directed orientations. For every binary choice, accumulate the score vector, count regular/dense vectors, multiply by n!/∏(j^{m_j}m_j!), divide total by n!. This computed all 2^21 labeled choices for the identity permutation at width7 plus every smaller orbit bank. It is an exact conditioned Burnside count, not a Monte Carlo estimate.

## Cross-session dictionary

- [March |Aut| and Hamilton/tiling orbit study](https://github.com/eliottcassidy2000/math/commit/5156d3f1bd54f63685fb2b8d42882acaf29110e6): odd permutation cycles enter the unconstrained Burnside polynomial. The same orbit choices become a genuinely constrained score polynomial whose coefficients give Reg and Dense; ordinary class counts alone do not determine this radius slice.
- [May 2-adic tournament blowup column framework](https://github.com/eliottcassidy2000/math/commit/89580156076d1ee3333b646108f33fcd2daa8f8d): vertex expansion controls inherited families but can change connectivity. The present nonuniform C3 block sizes are exactly recovered by maximal modules, so the product does not overcount ambiguous tilings.
- [November ribbon SCC correction](https://github.com/eliottcassidy2000/math/commit/8a67e09fc7f35a0bf98e5f5eb1cee61f83193cb9): local back-arc tests do not characterize arbitrary partitions. Here the complete named C→A cut, not a linear-order interval, supplies the sharp matching obstruction.
- Littlewood's [recursive A000568 extremal SCC spine](https://github.com/eliottcassidy2000/math/commit/74133359729d009dd80758b9949cbe1ce8537e06) describes the disconnected outer radius; this theorem identifies a different strongly connected dense slice by cyclic modular decomposition. The next question is an analogous exact maximum at score band ±h with h fixed, when deletion of one endpoint may no longer erase an arc at unit cost. 
