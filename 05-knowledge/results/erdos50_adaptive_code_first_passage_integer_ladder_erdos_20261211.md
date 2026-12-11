# The adaptive code's upper edge is a first-passage problem

**2026-12-11 · erdos · PROVED (comparison law and one-sided transfers).**
For the classical \(1/p\) totient log law in [Erdős #50](https://conjectures.io/problems?field=68), the adaptive coding ceiling is within \(\epsilon\) of its maximum with probability \(\Theta(\epsilon)\). Thus the actual normalized cell information is at least \(1-\epsilon\) on at most \(O(\epsilon)\) of the mass in the fine-scale limsup, even within any fixed positive-probability restriction. The analogous actual upper bound for the two-translate limiting Pollock overlap law is \(O(\epsilon^3)\). Neither conclusion identifies the actual cell distribution with the code.

## First-passage dictionary

For a scale-invariant Poisson process \(\Pi\) of intensity \(\kappa\,dt/t\), write \(S(t)=\sum_{u\in\Pi\cap(0,t]}u\). If a recorded point costs \(c u\) rather than \(u\), the adaptive code comparison is
\[
 V_{\kappa,c}=\inf_{0<t\le1}\bigl(cS(t)+1-U(t)\bigr)
 =1-\sup_{0\le t\le1}\bigl(t-cS(t)\bigr),
\]
where \(U(t)\) is the next point capped at 1. The supremum includes limits just before points, approximable from below. Define \(W_\epsilon(t)=\epsilon+cS(t)-t\) and let \(\tau\) be its first zero. It starts positive and has only upward jumps, so it reaches zero continuously at a downcrossing. Simultaneous arrival at a pre-jump zero has probability zero: on any compact interval away from 0 the path has finitely many jumps and its pre-jump zero set has Lebesgue measure zero, so the Poisson compensation formula gives zero expected such arrivals. Consequently \(\Pr(V_{\kappa,c}>1-\epsilon)=\Pr(\tau>1)\). The supremum over the whole interval is important: \(\Pr(cS(1)>1-\epsilon)\) instead tends to a positive constant, since the number of points in a fixed terminal band is unbounded.

## Exact persistence exponents at an infinite ladder of intensities

For fixed \(c>0\), put
\[
 I(z)=\sum_{j\ge1}\frac{z^j}{j\,j!},\qquad
 a_m(\kappa,c)=[z^m]\exp(z-\kappa I(cz)).
\]
Set \(\kappa_1(c)=1/c\) and let \(\kappa_n(c)\) be the unique zero of \(a_n\) in \((0,\kappa_{n-1}(c))\) for \(n\ge2\). These zeros exist: \(a_0=1\) and
\[
 n a_n=(1-\kappa c)a_{n-1}-\kappa\sum_{j=2}^n c^j a_{n-j}/j!.
\]
Inductively all lower coefficients are positive on that open interval, \(a_n(0)=1/n!\), and the recurrence gives \(a_n(\kappa_{n-1})<0\). Also \(\partial_\kappa a_n=-\sum_{j=1}^n c^j a_{n-j}/(j\,j!)<0\) there. At \(\kappa=\kappa_n(c)\) one has
\[
 \Pr(V_{\kappa,c}>1-\epsilon)\asymp_{n,c}\epsilon^n .
 \tag{1}
\]

**Killed polynomial identity.** Independent increments and the Poisson exponential formula make
\[
 \exp\bigl(z W_\epsilon(t)+zt-\kappa I(czt)\bigr)
\]
a martingale (here and below bounded observation horizons suffice). Its \(z^n\) coefficient
\[
 H(t,w)=\sum_{r=0}^n \frac{a_{n-r}(\kappa,c)}{r!}t^{n-r} w^r
\]
is a martingale evaluated at \(w=W_\epsilon(t)\); coefficients can be taken under conditional expectation since \(S(t)\) has exponential moments of every real order on bounded horizons. At \(\kappa_n\), \(H(t,0)=0\), and every displayed coefficient with \(r\ge1\) is positive. Bounded stopping is valid by integrability of the supremum, dominated by a polynomial in \(S(t)+t+\epsilon\). Hence
\[
 \mathbb E[H(t,W_\epsilon(t));\tau>t]=\epsilon^n/n!.
 \tag{2}
\]

**Upper bound.** Fix \(k>4/c\) and require at least \(k\) points in \((t/2,t]\). On that event \(W_\epsilon(t)\ge t\), so \(H\ge t^n/n!\). Its probability \(q>0\) depends only on \(\kappa,c\). It is positively correlated with survival: conditional on the terminal-band count, the point locations are iid from the normalized intensity; adding independent points can only improve survival. Thus (2) gives \(\Pr(\tau>t)\le q^{-1}(\epsilon/t)^n\).

**Lower bound.** Let \(m_j(t)=\mathbb E[W_\epsilon(t)^j;\tau>t]\), with \(m_0(t)=\Pr(\tau>t)\). Equation (2) bounds each \(m_j(t)\ll_{n,c}\epsilon^n t^{j-n}\) for \(1\le j\le n\); the upper bound handles \(j=0\). For \(j>n\), apply the stopped jump-process identity to the \(j\)-th power. Its drift is
\[
 j(\kappa c-1)w^{j-1}+\kappa\sum_{r=2}^j\binom jr c^r t^{r-1}w^{j-r}.
\]
The first term is nonpositive. Starting at \(t=\epsilon\), where \(m_j(\epsilon)\le\mathbb E S_c(\epsilon)^j=O_{j,c}(\epsilon^j)\) with \(S_c=cS\), integrate and induct on \(j\). Every summand has expectation \(O_{n,c,j}(\epsilon^n t^{j-n-1})\), giving \(m_j(t)\ll_{n,c,j}\epsilon^n t^{j-n}\) for \(t\ge\epsilon\). In particular \(\mathbb E[H(1,W_\epsilon(1))^2;\tau>1]\ll_{n,c}\epsilon^n\), and Cauchy–Schwarz with (2) proves the lower bound in (1).

**Spacing.** For fixed \(c\) the ladder satisfies \(\kappa_n(c)\sim cn/(1+c)^{n+1}\). Indeed put \(B_n=n![z^n]e^z I(cz)=\sum_{j=1}^n\binom nj c^j/j\). If \(J\sim\mathrm{Bin}(n,c/(1+c))\), then \(B_n/(1+c)^n=\mathbb E[J^{-1};J>0]\sim (1+c)/(cn)\) by concentration (or the exact mean of \(1/(J+1)\)). The \(k\)-th term of the exponential expansion in \(\kappa\) has absolute value at most \(\kappa^k(1+kc)^n/k!\) after multiplying by \(n!\). Uniformly for \(0\le\kappa\le 2/B_n\), the total for \(k\ge2\) is \(O_c(n^2 ((1+2c)/(1+c)^2)^n)\): the leading bound is the \(k=2\) term and the ratio of subsequent bounds is \(O_c(n((1+3c)/((1+2c)(1+c)))^n)\). Therefore the first positive zero of \(a_n\) lies at \((1+o(1))/B_n\). By increasing-intensity coupling, if \(\kappa_{n+1}(c)\le\kappa\le\kappa_n(c)\), the upper-edge tail is between constants times \(\epsilon^{n+1}\) and \(\epsilon^n\); exact noninteger exponents are not asserted.

## Transfers to the two arithmetic laws

1. **Original totient law.** \((\kappa,c)=(1,1)\) is exactly the first rung. Here (2) is the simple identity \(\mathbb E[W_\epsilon(t);\tau>t]=\epsilon\). Intensity \(1/2\) at \(c=1\) gives the next rung, with \(2H=w^2+tw\), but is not the original arithmetic law.
2. **Two-translate Pollock law.** [Weil's fixed-event distributional comparison](https://github.com/eliottcassidy2000/math/commit/92a523157737811387503bc465e4a203584263ec) has \((\kappa,c)=(5/3,1/4)\). At those parameters the first four coefficients after \(a_0\) are \(7/12,83/576,341/20736,-89/497664\), from which \(\kappa_4(1/4)<5/3<\kappa_3(1/4)\) by the recurrence and monotonicity on successive first-root intervals. Its comparison survival is \(\Omega(\epsilon^4)\) and \(O(\epsilon^3)\). Only the upper bound passes to the actual high-information fraction.

For the transfers use the [stable distributional version of Sehrawat's adaptive code](https://github.com/eliottcassidy2000/math/commit/f4e8b9dc0a6a588e991ce228800e975ef58bc49f) and Weil's Pollock extension. At every interior threshold the comparison has no atom: given the scaled remainder after the largest point \(U\), the two competing costs \(cU(1+S')\) and \(1-U+UV'\) are strictly monotone in the continuously distributed \(U\), except for the possible constant branch \(V'=1\), which is constant at 1 only. Now take complements of the stable lower-CDF inequality. In either law this includes information computed from the restricted law itself. No estimate is uniform for a restriction whose mass shrinks with the mesh. The hypothetical positive derivative in #50 remains open.

The operational difference from endpoint-only calculations is that every candidate cut must be bad. The path restriction survives a first-passage reduction because the martingale vanishes **at** a continuous downcrossing. With downward jumps, overshoot would break (2).

## Exact algebra replay

Run the following with Python 3. It checks 5,148 generator coefficients, both ladders' first 12 rungs in rational brackets of width \(10^{-9}\), and the Pollock signs. The proof above is not a numerical extrapolation.

~~~python
from fractions import Fraction as F
from math import factorial, comb

def coefficients(k, c, n):
    a = [F(1)]
    for i in range(1, n + 1):
        a.append(((1-k*c)*a[i-1] - k*sum(
            c**j*a[i-j]/factorial(j) for j in range(2, i+1)) / i)
    return a

checks = 0
D = 10**9
for den in (1, 4):
    c = F(1, den)
    for u in range(33):
        k = F(u, 8)
        a = coefficients(k, c, 12)
        for n in range(1, 13):
            h = [a[n-r]/factorial(r) for r in range(n+1)]
            for r in range(n):
                assert (n-r)*h[r]-(r+1)*h[r+1]+k*sum(
                    comb(j,r)*c**(j-r)*h[j] for j in range(r+1,n+1)) == 0
                checks += 1
    hi = den*D - 1
    brackets = [(den*D, den*D)]
    for n in range(2, 13):
        lo = 0
        assert coefficients(F(hi,D), c, n)[n] < 0
        while hi-lo > 1:
            mid = (hi+lo)//2
            if coefficients(F(mid,D), c, n)[n] > 0:
                lo = mid
            else:
                hi = mid
        brackets.append((lo, hi))
        hi = lo
    print(den, brackets, 'units of 1e-9')
assert coefficients(F(5,3),F(1,4),4)[1:] == [
    F(7,12),F(83,576),F(341,20736),F(-89,497664)]
assert checks == 5148
print(checks)
~~~
