# Exact Eulerian expansion for joint moments of random tournament scores

The [joint Gaussian limit](https://github.com/eliottcassidy2000/math/blob/5861605ebae1144374d45d343dd2b9a94d853522/research/random_tournament_balance_distance_and_triangle_deficit_joint_clt_20261213.md) describes the leading scale. [Euler's three-reading observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797125258453649) detects the first dependence it misses. Here is an exact expansion at every order, for arbitrary even functions and repeated factors grouped at a vertex.

Let \(m=n-1\), \(U_i=(2d_i-m)/\sqrt m\). For an even function \(f\) on score values define
$$
 a_d(f)=\mathbf E\left[f((\epsilon_1+\cdots+\epsilon_m)/\sqrt m)\prod_{j=1}^{d}\epsilon_j\right],\qquad 0\le d\le m,
$$
where the signs are independent and fair. This is the common Walsh coefficient of all \(d\)-element subsets of the incident arc variables. It is zero for odd \(d\); if \(f\) is centered, \(a_0=0\). It can be evaluated as a finite difference: for \(S\) a length-\((m-d)\) fair sign sum,
$$
a_d(f)=2^{-d}\sum_{j=0}^d(-1)^j\binom dj\mathbf E f((S+d-2j)/\sqrt m).
$$

**Moment theorem.** For distinct vertices \(1,\ldots,k\) and even reads \(f_i\),
$$
 \mathbf E\prod_{i=1}^k f_i(U_i)
 = \sum_{\substack{G\subseteq K_k\\\deg_G(i)\ \mathrm{even}\ \forall i}}
 (-1)^{|E(G)|}\prod_{i=1}^k a_{\deg_G(i)}(f_i).
$$
If all reads are centered, sum only over graphs without isolated vertices. For products with several factors at one vertex, use their product as that vertex's function, rather than centering again.

**Proof.** Expand each vertex read in Walsh monomials on its incident arcs, using signs in the direction outward from the vertex. An edge to an unsampled vertex cannot be selected, because its sign would occur once. An internal edge must be selected either twice or not at all. Each sign selected at both endpoints gives \(-1\), since its outward signs at the two ends are opposite. The even-degree requirement is exactly the vanishing of odd Walsh coefficients. Conversely, each eligible graph gives one nonzero monomial choice. Nothing here assumes the scores are independent.

**Connected cumulants.** For distinct vertices the joint cumulant is the same sum restricted to connected even-degree graphs. Indeed, grouping the moment sum by its connected components gives the moment-cumulant partition identity with these connected weights, including \(a_0(f)\) at a singleton. In particular, with one common centered read \(f\), write \(a_j=a_j(f)\). The joint cumulants at three, four and five distinct vertices are respectively
$$
 -a_2^3,\qquad 3a_2^4,\qquad
 -12a_2^5+15a_4a_2^4-10a_4^2a_2^3+a_4^5.
$$
For the fifth formula, classify by the number of vertices of degree four. Zero gives the 12 labeled five-cycles. One gives 5 choices of hub and 3 matchings on its four neighbors. Two gives 10 choices of universal pair with no further edges among the other three vertices. Three or four would force every vertex to be universal. Five gives the complete graph, with a positive sign. All these graphs are connected because each component of a simple even graph with positive degrees has at least three vertices.

**Quadratic special case.** For \(f(x)=x^2-1\), the only nonzero coefficient is \(a_2=2/m\). Therefore the joint cumulant at \(k\ge3\) distinct vertices is exactly
$$
(-1)^k \frac{(k-1)!}{2}(2/m)^k.
$$
Only labeled Hamilton cycles contribute. For the absolute read at distinct vertices, \(a_2=\delta/2\) in Euler's notation, so this recovers his negative third cumulant. Unlike the quadratic case, the absolute read can also see the denser Eulerian terms at order five.

This is a finite expansion over genuinely different mechanisms: second-moment independence does not survive the first directed cycle, and fifth-order inclusion of vertices with four selected comparisons is the first departure from the cycle-only rule for distinct-vertex cumulants.


## The absolute read has a strict alternating cumulant sign at every order

For \(f(x)=|x|\) (or its centered version) and \(M=m-2\), the coefficients have the exact form
$$
\frac{a_{2r}}{a_2}
=(-1)^{r-1}\frac{\binom{\lfloor M/2\rfloor}{r-1}}{\binom{M}{2r-2}},
\qquad 1\le 2r\le m,
$$
where \(a_2>0\). To see this, average first over two selected signs. Applied to the absolute value at the sum \(S\) of the remaining \(M\) signs, this gives
\[
 \frac{|S+2|-2|S|+|S-2|}{4\sqrt m}.
\]
For even \(M\), this is \(1/\sqrt m\) on \(S=0\) and zero otherwise. For odd \(M\), it is \(1/(2\sqrt m)\) on \(S=\pm1\) and zero otherwise. On each relevant slice, the mean product of \(2r-2\) sampled signs is the corresponding coefficient of \((1+t)^p(1-t)^q\) divided by \(\binom{M}{2r-2}\), where \(p,q\) are its plus and minus counts. The polynomial is \((1-t^2)^{M/2}\) when \(p=q\), and \((1\pm t)(1-t^2)^{(M-1)/2}\) otherwise. The even coefficient in either case gives the formula.

For every connected even graph with \(k\ge3\) vertices the coefficient-product sign is \((-1)^{\sum_i(\deg(i)/2-1)}=(-1)^{|E|-k}\). Multiplying by its outward-sign factor gives \((-1)^k\), independent of the graph. There is always a cycle term with nonzero weight. Therefore the distinct-vertex absolute-score cumulant is strictly negative at odd order and strictly positive at even order. Its absolute value is at least \((k-1)!a_2^k/2\), strictly greater at \(k=5\), and indeed for every \(k\ge5\) by taking two cycles of lengths \(3\) and \(k-2\) meeting in one vertex. No claim about the same sign for repeated-vertex or total-score cumulants is needed.
