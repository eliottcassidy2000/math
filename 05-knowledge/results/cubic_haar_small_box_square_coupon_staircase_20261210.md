# Small boxes: the cubic Haar threshold becomes a square-coupon staircase

The [profinite Haar threshold](https://github.com/eliottcassidy2000/math/commit/8460bbbb32d638c65e66166c680c04e4c7e5ab1d) and Euler's \(B\asymp n\) phase correction concern a critical cutoff below the edge of the box. When \(n\asymp B\log B\), the first failing prime is instead selected by the exact integer number of square multiples in the box. The phase now has macroscopic plateaux.

Sample \(n=n(B)\) independent uniform coefficients in \(\{1,\ldots,B\}\). Eligible primes are \(p\equiv2\bmod3\) and \(p=3\). At such a prime, the cubic output is Haar exactly when the coefficient valuation list contains 0, 1 and 2, by the earlier recurring-band criterion. Write \(P_B\) for the first eligible prime that fails this. For any fixed integer \(m\ge1\), suppose
\[
      \frac{mn}{B}=\frac12\log B-\log\log B+s+o(1)
\]
with fixed real \(s\). Set \(\alpha_m=(m+1)^{-1/2}\), \(\beta_m=m^{-1/2}\). Then in the band \(p/\sqrt B\in(\alpha_m,\beta_m)\), missing valuation-two primes converge as a point process to a homogeneous Poisson process of intensity \(e^{-s}\) on that interval. There is no earlier failure with probability \(1-o(1)\). In particular for \(\alpha_m<x<\beta_m\),
\[
   \Pr(P_B>x\sqrt B)\longrightarrow \exp(-e^{-s}(x-\alpha_m)).
\]
As a weak limit \(P_B/\sqrt B\) is the first of these Poisson points, with an atom at \(\beta_m\) if the band comes up empty. At \(m=1\), the remaining mass means the first eligible prime strictly above \(\sqrt B\), where a valuation-two coefficient is impossible. It follows that the probability of Haar at every eligible prime through \(\sqrt B\) tends to \(\exp[-(1-1/\sqrt2)e^{-s}]\) on that first transition.

## Coupon counts and edge control

Write
\[
 D_p=\lfloor B/p^2\rfloor-\lfloor B/p^3\rfloor .
\]
Exactly \(D_p\) positive coefficients in the box supply valuation two. On the \(m\)-th band \(D_p=m\) for large \(B\), since \(p^3>B\). For any fixed set of distinct primes in compact subintervals of that band, their valuation-two coefficient sets are disjoint: the product of any two of their squares exceeds \(B\). Therefore the probability all \(j\) named slots remain absent is exactly \((1-jm/B)^n\), asymptotic to
\[
  \bigl(e^{-s}\log B/\sqrt B\bigr)^j
\]
for each fixed \(j\), with a uniform relative error because \(n=O(B\log B)\). The prime number theorem in progressions mod 3 gives \((b-a+o(1))\sqrt B/\log B\) eligible primes in \((a\sqrt B,b\sqrt B]\) for fixed positive \(a<b\). Mixed factorial moments on disjoint intervals now give independent Poisson counts. The same first-moment bound uniformly controls short endpoint strips by taking fixed strip widths to zero. The exceptional prime 3 does not affect the limit.

For \(p<\alpha_m\sqrt B\), excluding an optional equality endpoint, \(D_p\ge m+1\) for all large \(B\): beyond \(B^{1/3}\) this follows directly from the floor, and below \(B^{1/3}\) the number of admissible multiples grows at least on the order of \(B^{1/3}\). The union bound for missing valuation two is \(O((\sqrt B/\log B)e^{-(m+1)n/B})=o(1)\). Missing valuations zero or one anywhere below \(\sqrt B\) also has probability \(o(1)\): each prime has a fixed positive proportion of valuation-zero entries, and at least a constant times \(\sqrt B\) entries of valuation one, uniformly in that range. Above the band if \(m>1\), every nonempty fixed scaled subinterval immediately to its right, within the \(m-1\) coupon band, has a diverging expected number of failures. Its second factorial moment has relative error \(o(1)\) by the same disjoint-set calculation with \(m-1\), so it contains a failure with probability \(1-o(1)\). When \(m=1\), use existence of eligible primes in every fixed scaled interval above \(\sqrt B\). These bounds prove the stated boundary atom.

Away from transitions, if \(n/(B\log B)\to c\in(0,\infty)\) with \(1/(2c)\) not an integer, put \(m=\lfloor1/(2c)\rfloor\). Then \(P_B/\sqrt B\to1/\sqrt{m+1}\) in probability. For \(m\ge1\), all bands with at least \(m+1\) coupons have vanishing failure probability in total, whereas any fixed initial slice of the \(m\)-coupon band has diverging expected failures and the second-moment bound. For \(m=0\), all primes through \(\sqrt B\) pass with high probability, so the limit is 1. The law concerns Haar at eligible primes, not surjectivity or Haar at the excluded split primes.
