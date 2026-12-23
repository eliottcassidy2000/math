# All-nullity tournament census and the disappearing eightfold clock

Extends Shannon's [Witt-index theorem](https://github.com/eliottcassidy2000/math/commit/eac2014c68d61a10d6563a109031947194c32c6f). All matrices are over F2; B=I+A(T), so B+B^t=I+J and x^t Bx=Q(x)=binom(|x|+1,2) mod 2.

## All intermediate ranks, without enumerating tournaments
Let S(n,d) count totally singular d-subspaces for Q. For each such U, choose a basis beginning with U. Requiring BU=0 fixes its first d columns and, by the prescribed polarization, its first d rows. In the remaining (n-d)-square block the diagonal and symmetric sums are fixed, leaving exactly 2^binom(n-d,2) choices. This proof works for nonmaximal U too.

Write N(n,j) for the number of labeled tournaments with nullity j. Double-count (B,U) to get
  sum_{j>=d} [j choose d]_2 N(n,j) = S(n,d) 2^binom(n-d,2).
Thus triangular backward subtraction computes every rank distribution. Equivalently Gaussian binomial inversion gives N(n,k)=sum_{d>=k} (-1)^(d-k)2^binom(d-k,2)[d choose k]_2 S(n,d)2^binom(n-d,2).

Here are closed S formulas. Set S(n,0)=1, values outside possible dimensions zero.
* Even n=2m: epsilon=+1 for n=0,6 mod8, -1 for 2,4. Put z(h)=2^(2h-1)+epsilon 2^(h-1). For d<=m, S(n,d)=prod_{i=0}^{d-1} [2^i(z(m-i)-1)/(2^d-2^i)]. To count the next ordered vector after i singular basis vectors, pass to U^perp/U, a quadratic space of dimension 2(m-i) with unchanged sign, and lift its nonzero singular vectors.
* Odd n=2m+1 with n=1,5 mod8: the radical is nonsingular, so each isotropic d-space in the symplectic quotient has exactly one singular lift. Replace z(m-i)-1 above by 2^(2(m-i))-1.
* Odd n=3,7 mod8: the radical is singular and the quotient quadratic space has the same sign as the even (n-1)-coordinate complement. S(n,d)=2^d S(n-1,d)+S(n-1,d-1), splitting subspaces transverse to and containing the radical.

Exact labeled counts by increasing nullity (zero suffixes omitted):
1: 1; sum 1
2: 2; sum 2
3: 6, 2; sum 8
4: 24, 40; sum 64
5: 304, 600, 120; sum 1024
6: 8448, 19040, 5040, 240; sum 32768
7: 541184, 1209088, 328160, 18480, 240; sum 2097152
8: 73056256, 155243520, 38304000, 1814400, 17280; sum 268435456
9: 19871236096, 39742464000, 8762664960, 340761600, 2350080; sum 68719476736
10: 10492011610112, 20328272363520, 4216841502720, 146419384320, 827228160; sum 35184372088832
11: 10743819855200256, 20805658955743232, 4325258912071680, 153078203351040, 980265369600, 827228160; sum 36028797018963968
12: 21648797007121219584, 42621069107837009920, 9165972864761856000, 348509561998540800, 2624311850434560, 3441269145600; sum 73786976294838206464

## Fixed nullity loses the eightfold phase asymptotically
For fixed d, the formulas give S(n,d)~2^(dn-d(d+1)/2)/|GL(d,2)|, using the ordered basis denominator |GL(d,2)|. The normalized expected number of d-spaces in ker B tends to 1/|GL(d,2)|, since each such space has probability 2^(-dn+d(d+1)/2) of lying in the kernel. (The d-space count satisfies the same limiting moments as an independent uniform square binary matrix.) The eightfold phase remains decisive at the extremal Witt index but vanishes from each fixed-order incidence moment. This distinction matters for tournament/A000568 coarse observers: extremal rank and typical small-nullity statistics are not interchangeable.

Proof scope: labeled tournaments, not converse orbit counts or Chan-Pak.

Archive roots: [adaptive quadratic reads/symplectic rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-quadratic-reads-symplectic-rank-and-leaf-divisibility.md), [bordered null graph triangles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bordered-null-graph-triangles-and-quadratic-agreement.md), [whole-context trace normalization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/context-trace-faults-and-binary-normalization.md). The first counts singular fibers, the second distinguishes null-partner geometry from a rank number, and the third motivates preserving actual marked kernel rather than a scalar summary.
