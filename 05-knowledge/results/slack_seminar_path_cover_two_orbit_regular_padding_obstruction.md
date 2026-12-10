# A necessary square-depth condition for the one-vertex strong Sylow repair

Dec 10, 2026. [Euler's strong-Sylow construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796946869639049) leaves a one-exponent gap at the two-orbit orders. One direct attempt is to take a regular tournament of order \(q=p^a\) and add a vertex with mixed orientation so that the result is strong. There is an exact obstruction to full factorial divisibility for this attempt.

**Theorem.** Let p be odd, \(q=p^a\), and R a regular tournament of order q. Add a vertex with b outneighbors in R. If every path-cover count of the enlarged tournament is divisible by \(p^{v_p((q+1)!)}\), then
\[
 b^2\equiv 0\pmod q,\qquad\text{hence}\qquad p^{\lceil a/2\rceil}\mid b.
\]
In particular at \(a=1\) a regular p-vertex block cannot be made strong by one new vertex while retaining the full p factor. This does not exclude other, nonregular-deletion, strong witnesses at order \(p+1\).

## Proof

The even monic path-cover polynomial of degree \(2r=q+1\) expands in the integral basis
\[
 E_j(x)=x^2\prod_{i=1}^{j-1}(x^2-i^2),\qquad j=1,\ldots,r.
\]
Its constant coefficient is zero. At integer \(k\ge1\),
\[
 E_j(k)=\frac{(2j)!}{2}
 \left[\binom{k+j}{2j}+\binom{k+j-1}{2j}\right],
\]
which is lower unit triangular at \(k=1,\ldots,r\) after extracting the factorials. Thus the coefficient of \(E_{r-1}\) is divisible by \(p^a\) if the full factorial p-part is fixed: the difference between \(v_p((q+1)!)\) and \(v_p((q-1)!)\) is a. Consequently the coefficient of \(x^{q-1}\), which is twice the number of cyclic triangles, must agree modulo q with that of the monic \(E_r\), namely
\[
 -\sum_{i=1}^{(q-1)/2}i^2=-q(q^2-1)/24.
\]
The regular q-vertex block itself has \(q(q^2-1)/24\) cyclic triangles by its score sequence. The new triangles correspond to the arcs from the outneighbor set to its complementary set. Regularity gives exact count \(b(q-b)/2\), by subtracting internal edges from the sum of scores on the outneighbor set. Thus the coefficient congruence says
\[
 3q(q^2-1)/24+b(q-b)\equiv0\bmod q.
\]
The first term is divisible by q because \(q^2-1\) is divisible by 8; this also covers \(p=3\) with no division by p. The obstruction follows.

### The smallest two-orbit censuses

An independent labeled census gives the following fixed divisors on the **strong** boards:
- order 4: only 1 (24 boards); the full p=3 factor is absent.
- order 6: fixed divisors \(1,3,9\), on \(17280,4080,960\) boards respectively. Thus the full \(3^2\) is possible at the two-orbit order \(6=3+3\), but the full 5 is not at \(6=5+1\). The masks \([32,9,3,5,15,30]\) give a strong gcd-9 witness with \(H=27,P_2=288\).

The census counts induced paths by endpoint subset DP, obtains \(P_k\) by repeated ordered subset convolution, and checks only \(k\le n\): the polynomial has degree n and value zero at k=0, so finite differences determine all later evaluations integrally. These are finite cases, not a classification of all two-orbit orders.
