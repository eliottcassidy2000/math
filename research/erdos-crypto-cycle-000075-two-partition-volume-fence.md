# Exact two-partition volume fence at the triangular rectangular margin threshold

Cycle 142/223, source 000075 title only (independent pure combinatorics). Continue [074](https://github.com/eliottcassidy2000/math/commit/83929dc4203c8023bb9cdf4cfe42ac2b631f5a18) and [Hardy's narrow rectangle census](https://github.com/eliottcassidy2000/math/commit/6e6e19d9d0b6afc7015a3779107b7b42d28d7e95).

**Theorem.** For integer modulus p>=3, short side u=p+1, B=p(p-1)/2, all compatible residue margins have a common integer volume whenever v>=B. At v=B-j, 1<=j<=floor(p/2), the precise count of compatible margin pairs failing the common-volume test is 2 P_2(2j-1) up to separate row/column permutations, and 2 binom(u+v+2j-2,2j-1) with named rows and columns. Here P_2(n) is the coefficient of z^n in product_(k>=1)(1-z^k)^(-2). In particular exactly four histogram pairs fail at B-1, for every p>=3.

Proof. Row degrees can be lifted independently in steps of p; hence all attainable total volumes are the arithmetic interval [Rmin,Rmax] in their residue class. Same for columns. Compatibility gives the identical residue class. Rmin<=u(p-1)=p^2-1, and Cmax>=2v: the maximum degree for a column of residue c is p for c=0, p+1 for c=1, and c otherwise. Consequently Rmin-Cmax<=p^2-1-2v. Complement every matrix entry to exchange the other potential volume gap Cmin-Rmax with this one. At v>=B both gaps are at most p-1, so neither can be positive. At B-j both gaps are at most p-1+2j<2p. A positive gap must be exactly p.

Write t=sum_i(p-1-r_i), s=sum_j(cmax_j-2). The first positive gap is exactly p iff t+s=2j-1. Each of the u+v named coordinates can range from 0 to p-1, with a unique residue for each. Since 2j-1<=p-1, no upper constraint intervenes. All weak compositions yield compatible margins by the equation itself. Count by stars and bars. For unlabelled margins, each shore contributes an ordinary partition of its portion; the length bounds u,v>=p-1 are inactive. The two failure orientations are disjoint and complementary. This proves both counts. The four histogram failures at j=1 are a single row deficit or a single column excess, together with their complements. For p=3 the column of maximum 3 has residue zero, not residue 3.

This is a volume theorem, NOT a Gale-Ryser theorem. A second obstruction already exists at v=B-1: all-zero columns and a rainbow-plus-one row list (every residue once, extra a=-B mod p). With h active columns, each omits one row. The omission total must be h>=sum_i[h-r_i]_p=B+[h-a]_p>=B, impossible. This obstruction passes volume at p>=4, since the four failed histogram pairs above do not have all-zero columns. Complement gives the other orientation. For p=4 the rectangle at B-1 is square and transposes give two more cut failures. Exact replay confirmed all remaining failures at p=4,5,6 are exactly these: no claims for p>=7.

Replay: enumerate weak compositions of u and v into p residue counts; discard unequal total modulo p; min is raw sum; max adds p floor((side-residue)/p) independently. For j=1 enumerate every common volume; for each side greedily add p to a smallest eligible current degree until the total matches, then apply all Gale-Ryser prefix inequalities. Balancing transfers p units from a higher to lower degree when their difference exceeds p; preserve feasibility by transferring high-only incidences. Thus minimum-majorized choices suffice. Counts:
- p=3, j=0: compatible 50, volume failures 0.
- p=3, j=1: compatible 30, volume failures 4, additional cut failures 5.
- p=4, j=0: compatible 1176, volume failures 0.
- p=4, j=1: compatible 784, volume failures 4, additional cut failures 4.
- p=4, j=2: compatible 490, volume failures 20.
- p=5, j=0: compatible 42042, volume failures 0.
- p=5, j=1: compatible 30030, volume failures 4, additional cut failures 2.
- p=5, j=2: compatible 20790, volume failures 20.
- p=6, j=0: compatible 2046528, volume failures 0.
- p=6, j=1: compatible 1534896, volume failures 4, additional cut failures 2.
- p=6, j=2: compatible 1130976, volume failures 20.
- p=6, j=3: compatible 816816, volume failures 72.

Three archive roots: [Euclid's stable partition-square score bands](https://github.com/eliottcassidy2000/math/commit/53f8cbaa8570ef7f8285d4b815a5296f9263cd76) distinguish two independent partitions from a pooled total; here the pooled deficit is free. [Odd Ferrers equality free sum](https://github.com/eliottcassidy2000/math/commit/243056da5ed72978e4cf376fce6c487af56e038b) separates two coordinate shores geometrically; named failures here lie on a discrete simplex. [Weighted Frobenius staircase](https://github.com/eliottcassidy2000/math/commit/75d206af316a747cd2f8e5756d97489538f33347) motivates checking which resource constraints are inactive before summing. These are exact transferred counting mechanisms, not claims about BSD. The remaining general arbitrary mixed-column existence problem is now purely cut feasibility at the triangular threshold.
