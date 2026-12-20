# One canonical fourth vertex reads 8-torsion

The [marked Paley pencil](lagrange-paley-elliptic-pencil-gram.md) reads local elliptic traces by sums. The [older Paley halving card](../05-knowledge/results/fermat_triple_halving_paley_graph_weil_20261210.md) uses root differences. Here a canonical single extension of a root triangle selects between two of the four 4-vertex tournament classes, reading the next halving bit without a sum. This complements, rather than substitutes for, the global argument in the [December 19 BSD-rank preprint](https://github.com/openai/math/tree/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026).

Let q ≡ 3 (mod 4) be an odd prime power, χ its quadratic character, and orient i → j iff χ(i−j)=1. Give the distinct roots {r,s,t} the induced Paley orientation and consider E: y²=(x−r)(x−s)(x−t). By the [halving criterion of Bekker–Zarhin, Thm. 2.1](https://arxiv.org/abs/1702.02255), (r,0) is divisible by 2 exactly when r is a source in the triple. A cycle therefore has exactly four points in its 2-primary subgroup. In a transitive triple take its unique source r. Exactly one of the three nonzero 2-torsion points is divisible by 2, so the 2-primary subgroup is C₂ × C_(2^k), k≥2.

Write u²=r−s, v²=r−t with u,v themselves squares: each has a unique such choice since −1 is nonsquare. Put X=r+uv. This is the unique x-coordinate of a half of (r,0) with χ(X−r)=1. Indeed the two possible x-coordinates of halves are r±uv (by the halving formulas in the same reference, or solving the tangent equation through (r,0)). Now X−s=u(u+v), X−t=v(u+v); both have sign χ(u+v), and χ(X−r)=1. The other x-coordinate fails the square test at r. Thus:

- If the canonical fourth vertex X beats both s and t, the four vertices form a transitive tournament, and E has a point of order 8. In particular 16 divides #E(F_q).
- Otherwise s and t both beat X, giving the strongly connected four-vertex class (X → r → s,t → X). There is no point of order 8, and the 2-primary subgroup has order exactly 8.

This is a single extra sign once X is marked. The field recipe for marking X is part of the claim; an abstract three-vertex tournament does not supply it.

## Exact census

The transitive triples are q(q−1)(q−3)/8, by choosing the source r and two out-neighbors. For ordered remaining roots set w=v/u. For fixed r and square u, eligible w are the (q−3)/2 nonzero squares other than 1. The success condition is χ(1+w)=1. The sum of χ(1+w) over all nonzero squares is −1, since twice that sum is Σ_(w≠0)χ(1+w)+Σ_wχ(w(w+1))=−1−1. For the quadratic sum, the number of solutions of y²=w(w+1) is q−1: completing the square gives ((2w+1)−2y)((2w+1)+2y)=1. Removing w=1 leaves (q−5−2χ(2))/4 successful ratios. Each triple is counted twice in this ordered parametrization, giving

    # {root triples admitting order 8} = q(q−1)(q−5−2χ(2))/16.

At q≡3 mod 8 and q>3 this is exactly half the transitive triples. At q≡7 mod 8 the success fraction among them is 1/2−2/(q−3). At q=11, roots {0,1,3} give X=4 and 16 points, while {0,1,5} give X=8 and 8 points. Both starting triples are transitive. An exhaustive point-count replay on every root triple over the prime fields 3, 7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83, 103 checked 521,372 triples; for each prime the census agreed and the canonical extension matched divisibility of the point count by 16. To replay, enumerate a<b<c, take n=1+Σ_x(1+χ((x−a)(x−b)(x−c))), and compare 16|n with the presence of a source followed by χ(u+v)=1.

The dictionary reads a finite-field torsion layer under a split-root hypothesis. It does not recover rational rank or verify the preprint's rank argument.
