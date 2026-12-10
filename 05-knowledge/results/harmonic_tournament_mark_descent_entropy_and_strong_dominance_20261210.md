# Tournament-mark descent has sharp entropy, and strong flow dominates

[Shannon's invariant tournament count](https://github.com/eliottcassidy2000/math/commit/f4f24509104a7cf6aafb0ba1417882fa43281cd5) and [Euler's strong-flow test](https://app.slack.com/archives/C0CR5PHT4LR/p1796880357429669) reveal genuine losses for six marks. For many marks the total number of relational charts is much larger than the unordered census, and almost every tournament-marked object actually supports strong flow.

Fix a binary field size \(q\) and use either the Lagrangian or full Klein center space. Let \(T_r(q)\) be the number of descended geometric chart classes with \(r\) tournament-marked points, and \(T_r^{\rm str}(q)\) the number whose tournament is strongly connected. With \(L=\log_q r\), as \(r\to\infty\),
\[
\boxed{\quad
\log_2 T_r(q)=\frac{r^2}{2L}
 +O_q\!\left(\frac{r^2\log L}{L^2}\right),\qquad
\frac{T_r^{\rm str}(q)}{T_r(q)}=1-O_q(2^{-c_q r/L})
\quad}
\]
for some \(c_q>0\). The same logarithmic growth therefore holds with strong flow required. This is growth of actual structured objects, not the fraction of unordered supports that admit one.

## Entropy: there are not enough short odd cycles

In each twisted fixed center, the allowed projected line is \(\mathbb P^1_{\mathbb F_q}\) with at most ten geometric points deleted. Its available degree-\(d\) closed points are \(q^d/d+O_q(q^{d/2})\) as \(d\to\infty\), by the elementary finite-field point count and Möbius inversion. An invariant tournament only chooses cycles of odd lengths \(d_i\). For a fixed profile summing to \(r\), the number of choices is \(2^E\), where
\[
E=\sum_i(d_i-1)/2+\sum_{i<j}\gcd(d_i,d_j).
\]
All supports of size \(r\), before ordering, have at most \(O_q(q^r)\) possibilities by the squarefree divisor generating function of the line.

For the upper bound set \(D=L-3\log_q L\). The total number of geometric vertices available in cycles of size at most \(D\) is \(O_q(q^D)=O_q(r/L^3)\), even before deletion. All unordered-pair orbits touching one of these short cycles contribute at most \(O_q(r^2/L^3)\). For the others, \(\gcd(d_i,d_j)\le d_i d_j/D\). The same upper bound on the diagonal terms follows by replacing \((d_i-1)/2\) by \(d_i^2/(2D)\). Hence \(E\le r^2/(2D)+O_q(r^2/L^3)\). The exponential support count and the finite twisted center weights add only \(O_q(r)\) to the logarithm.

For the lower bound choose an odd \(d\ge\log_q(4r)\) as small as possible. Both degrees \(d,d+2\) have enough available cycles. Write \(r=md+k(d+2)\) with \(0\le k<d\); this is possible since \(d\) is odd and \(r\) eventually exceeds \(d(d+2)\). Then \(md=r-O_q(L^2)\). Take those \(m\) cycles of size \(d\) in a twisted chart that exists (the 5-cycle twisted count is positive in both center spaces). Their contribution alone is
\[
d\binom{m}{2}+\frac{m(d-1)}2=\frac{dm^2-m}{2}.
\]
This is \(r^2/(2L)-O_q(r^2/L^2)\). Averaging over the finite label group changes logarithms by only a constant. Thus cycles around degree \(\log_q r\) supply the asymptotically leading entropy.

## Strong flow costs exponentially little on the dominant profiles

An invariant tournament restricted to one odd Frobenius cycle is vertex-transitive, hence regular and strongly connected (a nontrivial one-way cut is incompatible with regularity). Collapse each such block to a vertex, keeping an arrow direction whenever at least one vertex comparison realizes it. The resulting directed graph on \(b\) blocks is semicomplete and determines strong connectivity of the original tournament. Between a \(d_i\)-block and a \(d_j\)-block the \(\gcd(d_i,d_j)\) independent fair comparisons are the full randomness of that seam.

A nonstrong block graph has a one-way cut. For a fixed cut with sides of sizes \(a,b-a\), the probability it is one-way is at most \(2\cdot2^{-a(b-a)}\). The union bound gives \(O(b\,2^{-b/2})\), for instance using \(a(b-a)\ge ab/2\) when \(a\le b/2\). This holds for each fixed support, without averaging over field points.

Profiles with \(b<r/(2L)\) carry negligibly little total weight. Indeed \(\gcd(d_i,d_j)\le(d_i+d_j)/2\) gives \(E\le (rb-b)/2\), at most \(r^2/(4L)\) in this range. Even after multiplying by all supports they are exponentially below the lower bound already obtained. For the remaining profiles, the cut estimate is \(O_q(2^{-c_qr/L})\) and remains so under the nonnegative twisted Burnside average. This proves the ratio statement.

Thus the finite obstruction at six marks is real; nevertheless most high-entropy relational structures use many odd blocks and have strong information flow. The small-field restriction does not leave their number merely exponential in the number of marked points: it changes the usual quadratic tournament entropy to the exact scale \(r^2/(2\log_q r)\).
