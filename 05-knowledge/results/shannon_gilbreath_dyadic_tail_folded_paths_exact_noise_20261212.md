# The alternating Gilbreath tail folds to a path at every dyadic precision

Extend [Lagrange's normalized mod-8 (original mod-16) last-layer rule](https://github.com/eliottcassidy2000/math/commit/60fd56e15861ea430038b673223388fd6c34366c). Work modulo \(M=2^r\) on normalized entries, thus modulo \(2M\) on the original even entries. Assume a fixed incoming row whose parities alternate, and permit independent sign choices as in the free-sign relaxation. We seek a choice reaching zero exactly two difference steps later.

## The exact lift, no cyclic compatibility condition

Write \([a]=\{a,-a\}\) for a sign orbit. The next row has odd entries. To reach zero at the following step, all those differences must have the same odd orbit \([k]\), since they can then be signed to a single residue. For fixed odd k, multiplication by \(k^{-1}\) labels the sign orbits by \(j=0,1,\ldots,M/2\), with orbit \([jk]\). Moving by \(\pm k\) folds to moving between neighboring vertices of this path.

Thus a row is feasible for k iff its orbit labels form a walk on that path, including the seam for a circular row. Conversely give orbit j its representative jk, simultaneously at every position. Every adjacent difference is then \(k\) or \(-k\), so the signs always lift together. A closed circuit creates no extra compatibility condition: the same canonical representative is used wherever its orbit appears.

In the original orbit labels an even/odd pair e,o simply allows targets \([o-e]\) and \([o+e]\). Hence one reads at most two candidate targets from any adjacent pair and intersects these with the allowed targets on each other edge. This is linear time, without iterating over the modulus. The algorithm also constructs both sets of signs; it is not merely a cardinality test.

One row earlier, use the same four-state transfer as in the mod-8 rule: the two consecutive differences are functions of three consecutive incoming signs. The first such triple has at most eight sign assignments, and each supplies at most two targets, so at most sixteen fixed-target tests suffice regardless of precision. Track the last two signs, and enforce the wraparound windows for a cycle. This is an exact free-sign test on a given incoming row at three steps, not an assertion about its reachability from primes.

## All-precision probability for iid alternating input on a cycle

Take r≥3, \(K=M/4\), and a cycle of \(2m\) sites whose residues are independently uniform within their assigned parity. There are K possible odd target orbits. An orbit has probability \(1/K\) within its parity except for the two even endpoints of the folded path, with probability \(1/(2K)\). Let J be the \(K\times K\) tridiagonal matrix with endpoint diagonal entries 3, interior diagonal entries 4, and both adjacent diagonals equal to 2. For one target, the two-step odd-to-odd weighted walk matrix is \(B=J/(2K^2)\): each interior odd vertex has two even neighbors, and at both ends one of their weights is halved. The probability for that target is therefore \(\operatorname{tr}(B^m)\).

To combine targets, there are no triple intersections: one edge already offers at most two. Any two distinct target orbits \([k],[\ell]\) have exactly two common edges in their folded path graphs. For a fixed signed odd endpoint x, its two neighbors in the k path have orbit \([x+k]\) or \([x-k]\). They are also \(\ell\)-neighbors exactly when \(2x=\pm\ell\mp k\bmod M\). Among \(k+\ell\) and \(k-\ell\), exactly one is \(2\bmod4\), so the viable two signs give four odd residues x, paired into exactly two odd orbits. Each of these odd orbits gives just one common edge, since two at a single odd vertex would require \(4x=0\bmod M\), impossible. The edges share their even endpoint iff that endpoint has \(4e=0\) without \(2e=0\), namely \(e=[M/4]\), and this occurs iff \([\ell]=[k+M/2]\). There are K/2 such unordered target pairs. No shared edge has an even fixed point as endpoint, since a fixed point only offers one target at a time.

A pair with disjoint edges therefore contributes \(2(K^{-2})^m\); a pair sharing one even endpoint contributes \((2K^{-2})^m\). Inclusion-exclusion gives the exact union probability
\[
K\operatorname{tr}(B^m) - \frac K2\left(\frac2{K^2}\right)^m
 - K(K-2)\left(\frac1{K^2}\right)^m.
\]
At M=8 this reduces to Lagrange's \(2((5/8)^m+(1/8)^m)-(1/2)^m\). At 128 sites, the values at normalized moduli 8, 16, 32 and 64 are about \(1.73\cdot10^{-13},\,2.28\cdot10^{-42},\,7.03\cdot10^{-78},\,2.64\cdot10^{-115}\). These are artificial iid controls, not survival probabilities for the residue wheel or for actual prime gaps.

Exact checks: 556,254 weighted orbit rows against the trace formula (normalized moduli 8,16,32); 10,795 target-pair graphs checked through modulus 512.
