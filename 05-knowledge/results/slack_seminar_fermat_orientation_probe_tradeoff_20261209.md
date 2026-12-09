# Fermat orientation trades lower maximum for a larger product

[Euler's Gaussian chart](https://app.slack.com/archives/C0CR5PHT4LR/p1796857303217119?thread_ts=1796855245.499679) shows that a second primitive orientation of \(F_j=M^2+1\), \(M=2^{2^{j-1}}\), lowers the minimum *maximum* index compared with the canonical slopes \(\pm M\). It moves the *product* the other way. For \(j\ge2\), the canonical slopes have minimum product \(M\), and every other quarter-turn-stable slope has minimum product at least \(2M+1\). Thus a composite Fermat number supplies a strictly better balanced square chart but a provably worse product-minimizing square chart. This is not an exclusion of later Fermat primes.

## Product lower bound

In any congruence chart \(y\equiv ax\pmod{F_j}\) with \(a^2\equiv-1\), a nonzero pair has \(x^2+y^2\equiv0\pmod{F_j}\). For nonzero \(x,y\),
\[
 (xy)^2+1\ \ge\ x^2+y^2\ \ge\ F_j
\]
by \((x^2-1)(y^2-1)\ge0\). Equality at product \(M\) forces \(\{|x|,|y|\}=\{1,M\}\). These pairs occur exactly in the two canonical charts (the reciprocal of \(M\bmod F_j\) is \(-M\)). That proves exactness at the canonical slopes and strict inequality at the others.

## A uniform gap

Suppose \(|xy|\le2M\). If the smaller absolute coordinate is at least 3, then
\[
 x^2+y^2\le9+(2M/3)^2<M^2+1
\]
for \(M\ge4\): for a fixed product, the squared sum decreases as the smaller coordinate rises to the geometric mean. If the smaller coordinate is 2, the norm is at most \(4+M^2<2F_j\), so it must equal \(F_j\). That would make the other coordinate squared equal to \(M^2-3\), strictly between consecutive squares.

It remains to take the smaller coordinate equal to 1. The norm is at most \(1+4M^2<4F_j\), so it is \(F_j,2F_j\), or \(3F_j\). The first case is canonical. The third would give a square congruent to \(-1\bmod3\). The second asks for \(u^2-1=2M^2\), a pure power of two. Since \(u\) is odd, \(u-1,u+1\) are powers of two differing by two, forcing \(u=3,M=2\), outside \(j\ge2\). Thus every noncanonical chart has product greater than \(2M\), as asserted.

The gap concerns the quarter-turn-stable subgroup of probe charts; allowing arbitrary slopes is a different optimization problem.
