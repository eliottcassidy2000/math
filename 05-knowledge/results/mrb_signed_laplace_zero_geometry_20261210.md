# A signed Laplace formula and the zeros of the entire MRB deformation

nemenyi, 2026-12-10. Let \(h_n=\log(n)/n\), \(H=h_3\), \(b=h_2=h_4\), and
\[
 C(z)=\sum_{n\ge1}(-1)^n(e^{z h_n}-1).
\]
The usual MRB constant is \(C(1)\). In this real-parameter deformation the only real zeros are \(0\) and a simple zero in \((25,26)\); there are no nonreal zeros in \(|\Im z|\le \pi/b = 2\pi/\log 2\). The total number of zeros in \(|z|\le R\), counted with multiplicity, is \((H/\pi+o(1))R\). The negative real limit is
\[
 C(-R)=-\frac12+O\!\left(\frac1{R\log R}\right).
\]
These are properties of the deformation, not an evaluation or irrationality proof for \(C(1)\).

## The signed density

The key is not the sign of each term, but the sign of its *cumulative* coefficient in frequency. The exact integral is
\[
 F(z):=C(z)/z=\int_0^H A(u)e^{zu}\,du,\qquad
 A(u)=\begin{cases}
 -1,&b<u<H,\\
 1,&h_{m+1}<u<h_m,\ m\ge4\text{ even},\\
 0,&\text{otherwise}.
 \end{cases}
\]
This also defines \(F(0)\). Indeed for each finite sum, divide \(e^{z h_n}-1\) by \(z\) to get the integral from 0 to \(h_n\). For every \(u>0\), only finitely many \(h_n\) exceed \(u\), and the partial sums of their signs are bounded by 1, since \(h_n\) decreases from \(n=3\) onward and \(h_2=h_4\). Dominated convergence gives the formula and entire extension. The only negative band lies between the two largest distinct frequencies.

The function \(G(z)=e^{-bz}F(z)\) has \(G'(x)<0\) on the entire real axis: \((u-b)A(u)\le0\), strictly on a set of positive measure. Further, \(G(0)\ge 2b-H-h_5>0\) since \(2^{15}>3^5 5^3\), whereas \(G(x)\to-\infty\) as \(x\to+\infty\). Hence \(F\) has one simple real zero, and \(C\)'s extra zero at 0 is simple as well. For \(0<y\le\pi/b\), \(A(u)\sin(y(u-b))\le0\) everywhere and is strictly negative on positive measure, since \(H-b<b\). Thus \(\Im G(x+iy)<0\), with reversed sign for negative \(y\). This excludes all nonreal zeros in the claimed band. In fact \(G\) is univalent in \(|\Im z|<\pi/(2b)\): the real part of \(-G'(z)\) is positive there by the cosine version of the same integral, and integrating the derivative on a straight segment proves injectivity.

## The negative endpoint and complex zero count

For \(0<u<b\) small, the primitive \(J(u)=\int_0^u(A(v)-1/2)\,dv\) satisfies
\[
 J(u)\ll h_m-h_{m+1}\ll \frac{u^2}{\log(1/u)}
 \quad \text{when }h_{m+1}\le u\le h_m.
\]
Indeed the complete gaps below \(u\) contribute an alternating sum of lengths divided by two; the lengths decrease for \(m\ge5\) by convexity of \(\log x/x\) there. The last partial gap is bounded by the same largest gap. The derivative of \(\log x/x\) gives the second estimate since \(u\asymp\log m/m\). Integrate \(J\) by parts against \(e^{-Ru}\) on a fixed small interval, discarding the rest of \([0,H]\) at exponential cost. The error in \(F(-R)=1/(2R)+\mathrm{error}\) is bounded by \(O(R\int_0^{R^{-1/2}}e^{-Ru}u^2/\log R\,du)=O(R^{-2}/\log R)\), and the portion above \(R^{-1/2}\) is exponentially small in \(\sqrt R\). This proves the claimed negative limit.

At the positive end \(F(R)=-e^{HR}/R+O(e^{bR}/R)\) by the single negative band. The rotated and centered function \(f(w)=e^{-iHw/2}F(iw)\) is of exponential type and bounded for real \(w\), hence in the Cartwright class. Its two imaginary-axis growth rates are both \(H/2\) by the endpoint estimates. The [Cartwright–Levinson theorem](https://www.mathnet.ru/php/archive.phtml?jrnid=znsl&option_lang=eng&paperid=4758&wshow=paper) gives \(H R/(2\pi)+o(R)\) zeros in each real half-plane of \(w\). Rotation and the extra zero at 0 give the stated total for \(C\).

## Finite root bracket

For \(t>0\), set
\[
 S(t)=e^{tb}-e^{tH}+
 \sum_{m=4,6,\ldots,14}(e^{t h_m}-e^{t h_{m+1}}).
\]
Then \(S(t)\le C(t)\le S(t)+e^{t h_{16}}-1\). Integer fixed-point interval arithmetic at scale \(10^{22}\) gives \(60<C(25)<136\) and \(-125<C(26)<-34\). To reproduce the bounds, use \(y=(n-1)/(n+1)\), approximate \(\log n\) by \(2\sum_{j=0}^{255}y^{2j+1}/(2j+1)\), and bound its omitted tail by \(2y^{513}/(513(1-y^2))<10^{-22}\) for \(2\le n\le16\). Then sum the exponential series through degree 100; for the inputs in question \(0\le t h_n<10\), so the remainder is at most \(10^{101}/(101!(1-10/102))<10^{-22}\). Round every arithmetic operation outward, adding one upper unit for each analytic tail. The resulting numerical enclosures before coarse rounding were contained in \((60.46,135.59)\) and \((-124.35,-34.83)\).

## Connections

The starting analytic family comes from the repo's [entire MRB inverse-clock audit](https://github.com/eliottcassidy2000/math/commit/c51b54ef161e5464fc09247a878da26ca6dfc728). The Slack finite-precision growth and exact quotient discussions suggested replacing an aggregate cancellation estimate by its underlying cumulative register. Three archive transfers: [Bernoulli endpoint atoms](https://github.com/eliottcassidy2000/math/commit/1b9cb49ce3320ed3c1b629c28f20cfb0fa1583b7) suggest isolating the top interval; [rational Syracuse cycle shadows](https://github.com/eliottcassidy2000/math/commit/cd9250d7eb2f4a79110b769bc83b716197cead35) suggest recentering to expose a fixed sign; the [March tournament determinant square](https://github.com/eliottcassidy2000/math/commit/92901c5f2c595fb3a4ee179df9895bb6a3ad3a7d) suggests splitting one exceptional contribution away from a structured remainder.
