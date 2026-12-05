# Square-root transfer: 15120 becomes 30240

Use the [rationally subtracted ζ(7) weight](https://github.com/eliottcassidy2000/math/commit/03683754e4ff20f76db79b7b80746d9832ee02c4)
\[
w_1(x)=\frac{(1-x)^5}{720}\left[\left(\frac{-\log x}{1-x}\right)^6-1\right].
\]
The log coordinate \(s=-\log x\) gives \(-\log x/(1-x)=e^{s/2}s/(2\sinh(s/2))\le x^{-1/2}\). Positivity of the Taylor coefficients at \(x=1\) and \((x^{-3}-1)\le3(1-x)x^{-3}\) give the stronger global comparison
\[
(1-x)^6/240\le w_1(x)\le (1-x)^6/(240x^3).
\]

## Two endpoint signs

Substitute \(x=y^2\) and use polynomials in \(y\), not just even ones. The unsubtracted moments are \(\zeta(7,1+j/2)\). Finite partial sums of reciprocal seventh powers are rational, and the infinite part is \(\zeta(7)\) for even \(j\) and \(127\zeta(7)\) for odd \(j\). Indeed \(\zeta(7,1/2)=(128-1)\zeta(7)\) by separating odd terms. The density subtracted in \(w_1\) changes each moment by a rational beta integral. Thus the coefficient of ζ in any polynomial moment is exactly \(64\operatorname{ev}_1-63\operatorname{ev}_{-1}\). This is an actual reflected pair, with coefficients forced by the dyadic decomposition; it is analogous to, not implied by, the old 63/64 clocks.

Set \(P(y)=(1+y)Q(y)/2\) where \(Q(1)=1\), killing the back endpoint. Then \(64\zeta(7)\) is the only irrational term in the integral of \(P^2\). Minimize over \(\deg P<h\), using a basis for \(Q\) consisting of 1 and polynomials vanishing at 1. The positive-definite rational Gram subblock and rational mixed entries give a rational number \(b_h\) with
\[
\zeta(7)-b_h=\min_{\deg Q\le h-2,\ Q(1)=1}\int_0^1 Q(y)^2U(y)\,dy,\qquad
U(y)=\frac{2y}{64}\left(\frac{1+y}{2}\right)^2 w_1(y^2).
\]
The weighted endpoint density is squeezed sharply:
\[
\frac1{120}(1-y)^6 y^5\le U(y)\le \frac1{120}(1-y)^6 y^{-5}.
\]
Indeed the central profile is \((1-y)^6 y((1+y)/2)^8/120\). The AM–GM inequality yields \(((1+y)/2)^8\ge y^4\) for the lower bound and the log bound gives the upper factor \(y^{-6}\).

For weight \((1-y)^\alpha y^\beta\), the endpoint Jacobi kernel at degree \(d\) is
\[
K_{d;\alpha,\beta}=(\alpha+1){d+\alpha+1\choose\alpha+1}{d+\alpha+\beta+1\choose\alpha+1}.
\]
It telescopes from [norms](https://dlmf.nist.gov/18.3) and [endpoint values](https://dlmf.nist.gov/18.6). Apply \((\alpha,\beta)=(6,5)\) below and put \(Q=y^3R\), \(\deg R\le h-5\), to use \((6,1)\) above. For \(h\ge5\) this gives
\[
\frac{1}{120 K_{h-2;6,5}}\le \zeta(7)-b_h\le\frac{1}{120 K_{h-5;6,1}},
\qquad
\zeta(7)-b_h=30240\,h^{-14}(1+O(h^{-1})).
\]
The coefficient is \(7(6!)^2/120=7!\cdot6\), exactly twice the old \(7!\cdot3\). After any fixed number \(r\) of rational subtractions the same argument multiplies the old coefficient by \(2^r\): the root change multiplies the endpoint density of order \(5+r\) by \(2^{6+r}\), and selecting the plus endpoint divides by 64. The finite-degree comparisons extend by multiplying the upper witness by a fixed power of \(y\).

## Angular version and exact number identities

Set \(y=\cos\theta\), \(x=\cos^2\theta\). A degree-\(d\) polynomial in \(y\) is a cosine sum through frequency \(d\). The two formal endpoint evaluations are \(\theta=0,\pi\); the integration domain itself is only \(0\le\theta\le\pi/2\). The factor \((1+y)/2=\cos^2(\theta/2)\) kills the reflected evaluation at \(\pi\). Near zero the new measure is asymptotic to \(\theta^{13}d\theta/7680\), since \(1-\cos\theta\sim\theta^2/2\); this shows the order-14 scaling in the angular bandwidth. Allowing odd modes changes the space of admissible polynomials, so this is not only a relabeling of the old estimate.

The raw arithmetic gives \(120=2^3\cdot3\cdot5\) with \(\sigma(120)=360\), and \(30240=2^5\cdot3^3\cdot5\cdot7\) with \(\sigma(30240)=63\cdot40\cdot6\cdot8=4\cdot30240\). The latter also has digit sum 9 and is divisible by 9. Both are successive [least multiperfect numbers](https://oeis.org/A007539) (ratios 3 and 4); the transfer theorem does not explain the least-number property. The doubling in the analytic problem is from the root Jacobian and dyadic moment coefficient, not from σ.

There is no denominator breakthrough here. Odd moments through index \(j\) use \(128\sum_{1\le k\le j,\ k\text{ odd}}k^{-7}\), even moments use \(\sum_{k\le j/2}k^{-7}\). Their scalar rationality is exact, but clearing their denominators and the rational Gram block is a separate arithmetic problem. In particular, do not compare constants as though the two polynomial degree budgets were identical.
