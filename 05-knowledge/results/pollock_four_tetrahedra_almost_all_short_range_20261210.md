# Four tetrahedra for almost every target, with one shorter range

December 10, 2026. Combines the [pointwise four-variable singular series](pollock_four_tetrahedra_local_cubic_discriminant_20261210.md), the [smooth Pollock completion](pollock_five_smooth_major_arc_20261210.md), and the diminishing-range method for ordinary cubes in [Brüdern and Wooley, *Three cubes and a minicube*](https://www.math.purdue.edu/~twooley/publ/2010wpminicube.pdf). The estimates below are proved for the shifted tetrahedral cubic; no result about the ordinary cube's exceptional set is assumed to transfer as a black box. No claim of literature priority is made.

**Theorem.** For any \(\epsilon>0\), all but \(O_\epsilon(X^{155/156+\epsilon})\) positive integers \(N\le X\) are sums of **four positive tetrahedral numbers**, all with even centered index, and with one centered index \(O(X^{10/39})\). This is density-one coverage by four, not the pointwise five-term Pollock conjecture nor the sharper finite-exception conjecture about four.

Work on \(X<N\le2X\). Use \(\Theta(2y)=(4y^3-y)/3\), \(G(y)=4y^3-y\), and target \(M=3N\). Put \(P=\lfloor X^{1/3}\rfloor\), \(L=\lfloor P^{10/13}\rfloor\). Let \(S\) be the smoothly weighted \(G\)-sum on the \(P\) scale, with nonnegative weight bounded by one and supported away from the endpoints of \((0,1)\) in the normalized variable. Choose its weight equal to one near all three-equal-coordinate solutions of \(3\cdot4t^3=M/P^3\) in this range. Let \(T\) be a nonzero smooth nonnegative weight bounded by one and supported inside \((0,1)\) at scale \(L\). We count with \(S^3T\).

## A mixed sixth moment

For any \(P^{2/3}\ll L\le P\) and these supports, orthogonality gives
\[
 \int_0^1 |S|^2|T|^4\ll_\epsilon
 P^\epsilon\big(PL^2+P^{-3/2}L^{21/4}\big).
\]
To see this, a contribution with distinct large variables must have their difference \(h\ll L^3/P^2\) since the large-index derivative is \(\asymp P^2\). The equal-variable contribution is \(O_\epsilon(PL^{2+\epsilon})\) by the ordinary fourth moment. For the remainder bound the weighted count by the unweighted one, with positive \(h\) by symmetry. It is bounded by the integral of \(\Phi|T_0|^4\), where \(T_0\) is the unweighted short sum and \(\Phi\) sums \(e(\alpha(G(x+h)-G(x)))\) over those shifts and a fixed \(O(P)\) positive interval for \(x\). Extending the ranges in this count only adds solutions.

For each fixed \(h>0\) the differenced polynomial is a strictly increasing quadratic on the long positive range. Its nonzero difference factors as \((x-y)\) times a linear function of \(x+y\) with nonzero slope. Given the nonzero frequency, the first factor is one of \(O_\epsilon(P^\epsilon)\) divisors, and specifying it determines the remaining coordinate. The zero frequency has only equal pairs. Thus the individual quadratic sum has fourth moment \(O_\epsilon(P^{2+\epsilon})\). Minkowski's inequality gives \(\|\Phi\|_4\ll_\epsilon (L^3/P^2)P^{1/2+\epsilon}\). By Hölder the other norm is at most
\[
 \left(\int|T_0|^8\right)^{1/4}
 \left(\int|T_0|^4\right)^{1/2}
 \ll_\epsilon L^{9/4+\epsilon},
\]
using the cubic eighth and fourth moments already established for \(G\). This gives the displayed estimate.

## Two completion scales

For \(B>0\) denote by \(\mathfrak M(B)\) the arcs at reduced \(a/q,\ q\le B,\ |\alpha-a/q|\le B/(qP^3)\). Fix small \(\delta>0\) and set \(V=L^{1-\delta}\), \(U=P^{1-\delta}\). On \(\mathfrak M(V)\) smooth Poisson completion applies to **both** lengths, with arbitrary power accuracy. For the short length, nonzero Poisson mode \(h\) has normalized linear derivative \(|h|L/q\), while the normalized cubic part's derivative is \(O(VL^3/(qP^3))\); their ratio is \(o(1)\). On \(\mathfrak M(U)\) completion still applies to \(S\) alone, to arbitrary power accuracy. Its main term on an arc is bounded by
\[
 \ll_{A,\epsilon} Pq^{-1/2+\epsilon}(1+P^3|\beta|)^{-A}
\]
by the same simple-stationary complete sum bound (and the unit derivative at \(2,3\)) and smooth nonstationary decay of the real integral.

On \(\mathfrak M(V)\) the four-factor main term extends to its full grouped singular series and real integral. At \(p\ge5\) the density for \(G\) at \(3N\) is exactly the earlier one by \(v=2y\); at \(2\) the \(G\)-map is a permutation, and at \(3\) the density is \(3\) for \(3\mid M\). Consequently the earlier pointwise lower bound and weighted absolute tail still hold, changing only these fixed factors. The real integral is \(\asymp L\) on the target range, by solving one large coordinate with bounded normalized Jacobian and allowing the short coordinate on a fixed positive-measure subset of its support. Its tail at \(P^3|\beta|>V/q\) is \(\ll_A L(1+V/q)^{-A}\) from the three long zero modes; the short mode needs only its trivial bound. Thus the grouped singular weights control both the q-tail and the integral tails by \(O(L N^\epsilon V^{-c})\) for a fixed \(c>0\) and small \(\epsilon\). Uniformly for each target the major term is \(\gg L(\log\log X)^{-C}\).

For the intermediate arcs \(\mathfrak M(U)\setminus\mathfrak M(V)\), use the long completion bound and \(|T|\le L\). Integrating the square of \(S^3T\), summing over at most \(q\) numerators, gives
\[
 \ll_\epsilon P^3 L^2
  \left(\sum_{q>V}q^{-2+\epsilon}
   +\sum_{q\le V}q^{-2+\epsilon}(1+V/q)^{-2}\right)
 \ll_\epsilon P^3L^2 V^{-1+\epsilon}.
\]

## The remaining arcs

Outside \(\mathfrak M(U)\) the usual Weyl bound and partial summation give \(\sup|S|\ll_\epsilon P^{3/4+\delta/4+\epsilon}\), as in the five-term note. Hölder gives
\[
 \int_{\alpha\notin\mathfrak M(U)} |S^3T|^2
 \le \sup |S|\left(\int |S|^8\right)^{1/2}
                     \left(\int |S|^2|T|^4\right)^{1/2}.
\]
Using the mixed moment, the right side divided by \(P^3L^2\) is
\[
 \ll_\epsilon P^{\delta/4+\epsilon}
       \left(P^{3/4}/L+P^{-1/2}L^{5/8}\right).
\]
The two exponents balance at \(L=P^{10/13}\), giving \(P^{-1/52+\delta/4+\epsilon}\). The intermediate arc bound is smaller. Bessel over the full complement of \(\mathfrak M(V)\), followed by the pointwise major lower bound, bounds the number of missing targets by \(O_\epsilon(P^{3-1/52+\epsilon})\) after reducing \(\delta\) and absorbing the fixed logarithmic loss. Translation back to \(X\) and summation over dyadic intervals prove the theorem.
