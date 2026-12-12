# Shared guards do not beat the log-squared span for independent one-point switches

Consider a bank of k distinct interior marked positions in an increasing word of ordinary even point offsets. Each marked position has exactly two fixed alternatives. The choice of one mark does not change another mark's two possible values; all 2^k assignments have the same point order. Suppose the first absolute-difference row of the *half-gap word* is identical for all assignments. Two neighbors on both sides of each switch suffice; one can discard the at most four boundary positions if needed.

Then every switch is of the protected six-site form, even if the guards were not prescribed, and allowing nearby switches to share guard sites does not improve the sharp span order. More strongly, if just **one assignment** is prime-tuple admissible, the span N satisfies
\[
                         N\gg k(\log(2k))^2.
\]
No common missing residue across all assignments is needed. The matching upper span for this class follows from [Euler's varying-shape all-admissible construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797062812469059). This is a statement about one-point switches erased at the first half-gap difference, not coordinated multi-point changes or later erasure.

## The switch forces its own guard geometry

Write the four adjacent half-gaps as (l,a,b,r) with the moving point between a and b. Toggling preserves a+b. Invariance of the middle difference |a-b| therefore says the unequal pair (a,b) is swapped. Invariance of the adjacent differences gives |l-a|=|l-b| and |r-a|=|r-b|, hence l=r=(a+b)/2=m. Thus, measuring ordinary points from the first guard endpoint x, the four fixed sites are x+2{0,m,3m,4m}; the two alternatives are x+2(2m±d), where d=|a-b|/2 is an integer with 0<d<m. Parity agreement is automatic.

Two switches cannot have index distance one: the sum of the two possible values of the first switch must equal the sum of its immediate neighbors, by the reflection just proved. Changing a neighboring switch changes the latter sum but not the former. Nor can the distance be two: this changes one guard gap while leaving the two immediate neighbors, and hence m, fixed. Thus switch indices differ by at least three. Distance three can share a whole guard (forcing equal m for those two switches), and distance four can share one guard endpoint. Taking alternate switches in their ordered list leaves at least half with pairwise disjoint protected intervals. At least half of those have widths O(N/k), by summing the disjoint widths. They supply distinct (x,m) with m<=C N/k and four fixed anchors per pair.

## The four fixed anchors alone pay for the sieve

Take a single admissible assignment. Its fixed anchors omit some residue r_p at every prime p; this assertion does not involve what the other assignments do. For fixed m, every center x avoids the classes r_p−2{0,m,3m,4m}. At primes p>=7, these are four distinct classes except when p divides m, when there is one. The [uniform upper-bound sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) therefore gives, for the centers in an interval of length O(N),
\[
 \#x \ll \frac{N}{(\log N)^4}\prod_{p\mid m}(1+C/p)
\]
with absolute C and constants. For clarity one can sieve by primes 7<=p<=N^epsilon with small fixed epsilon, using level N^1/2. The CRT remainder is O(4^omega(d)) for squarefree d uniformly in the positions of r_p. The standard upper-bound sieve then gives N times the sieve product plus a remainder O(N^1/2 polylog N), which is absorbed. The factors (1−4/p) have product of order (log N)^−4; a collision replaces such a factor by (1−1/p), costing at most 1+C/p. The finitely many smaller primes are unnecessary.

The extra cost has bounded average in m: expand the squarefree divisors to obtain
\[
 \sum_{m\le M}\prod_{p\mid m}(1+C/p)
 \le M\sum_{d\ge1}\frac{\mu^2(d)C^{\omega(d)}}{d^2}
 \ll M.
\]
Consequently k<<N(N/k)/(log N)^4, giving N>>k(log k)^2 since the k marks are distinct integer positions. This argument never sieves the two moving sites. It is the common four-anchor skeleton, forced by difference geometry, that blocks denser packing even when nearby switches share sites or almost all assignments fail arithmetic admissibility.
