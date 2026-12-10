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

## Two regular blocks: a quadratic interface condition

Let the two block sizes be odd \(u=p^\alpha,\ v=p^\beta\) with \(\alpha,\beta\ge1\), put \(P=p^{\min(\alpha,\beta)}\), and assume both induced blocks are regular. For each vertex y in the second block let \(a_y\) count its wins against the first; for each vertex x in the first block let \(b_x\) count its wins against the second. If the full \(p^{v_p((u+v)!)}\) fixed divisor survives the joining, then
\[
 \sum_y a_y^2+\sum_x b_x^2\equiv0\pmod P.
\]
Indeed for \(n=u+v\), the \((E_{r-1})\) coefficient in the same basis is divisible by P, since \(n-1\) is a unit and \(P\mid n\). Therefore the coefficient of \(k^{n-2}\) must match \(-n(n-1)(n-2)/24\) modulo P. The two within-block contributions are \([u(u^2-1)+v(v^2-1)]/12\) for twice the triangle count. Their sum with \(n(n-1)(n-2)/24\) is exactly \(n(u^2+v^2-n)/8\), which vanishes modulo P even at p=3. The cross-block contribution to twice the triangle count is \(\sum_y a_y(u-a_y)+\sum_x b_x(v-b_x)\), by regularity as before. The linear terms are divisible by P and leave the asserted quadratic condition. It constrains both sets of cross degrees simultaneously; it is not a sufficient strongness or divisibility criterion.


In fact the two-block test admits internal irregularity. Let
\[
 r_x=d_{A}(x)-(u-1)/2,\qquad s_y=d_{B}(y)-(v-1)/2
\]
be within-block score deviations, and write \(c_x=v-b_x\), the number of reversed cross arcs at x relative to the ordered join \(A\to B\). Under the same full divisibility assumption,
\[
 \sum_x(r_x-c_x)^2+\sum_y(s_y+a_y)^2\equiv0\pmod P.
\]
To see this, internal nonregularity subtracts \(\sum r_x^2+\sum s_y^2\) from twice the baseline triangle count. The signed cut for the outneighbors of a fixed opposite vertex adds twice the sum of the deviations on that cut. Summed over all opposite vertices those terms are \(-2\sum_x r_xb_x-2\sum_y s_y a_y\), since the deviations sum to zero in each block. Together with the regular cross quadratic terms, this completes the squares; replace \(b_x\) by \(-c_x\bmod P\). This is a two-block version of the one-apex score constraint.

In particular, if both blocks are regular and t cross arcs are reversed relative to a one-way join, the sum of the two degree-square sequences is \(2t\) plus twice the number of unordered pairs of reversed arcs sharing an endpoint. This is at most \(t(t+1)\), and positive for \(t>0\). Therefore a strong full-factorial repair of that join needs at least the smallest integer t with \(t(t+1)\ge P\) reversed arcs. The same lower bound applies in the opposite orientation. A star attains the stated maximum of the degree-square expression, so the sparsity cutoff does not arise from a loose factor of two in Cauchy–Schwarz.
