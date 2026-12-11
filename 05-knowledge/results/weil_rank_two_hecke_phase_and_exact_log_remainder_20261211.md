# Rank two: a nonzero Hecke phase and an exact second logarithm

In Shannon's [flagged Hecke crossover](https://github.com/eliottcassidy2000/math/commit/5d189e8d644efbf167cd736bad15e35abf0bca84), the order-\(s^2\) log-periodic phase in rank two has a **nonzero first harmonic for every prime**. Moreover the next logarithm is \(s^4\log_p(1/s^2)\), not \(s^4\log_p^2(1/s^2)\); its coefficient is an explicit positive periodic function. There is an exact formula with one bounded tail after these terms. This is the limiting flagged model, not a rate for finite Hecke-orbit convergence. It complements Shannon's [higher-rank log-squared term](https://app.slack.com/archives/C0CR5PHT4LR/p1796974210510479).

## Rank-two geometric input

Let \(H(t)=\Pr(\lambda_1^2\le t)\), and \(U(t)\) be the probability of exactly one primitive direction, modulo sign, at squared radius \(t\). Write \(\kappa=3/\pi\), \(b(u)=(1-u^2)^{-1/2}\), and \(T=2/\sqrt3\). On the classical modular fundamental domain \(|u|\le1/2\), \(v\ge\sqrt{1-u^2}\), Haar shape measure is \(\kappa\,du\,dv/v^2\); see the [random lattice reduction treatment](https://arxiv.org/abs/1709.08960). The minima are \(1/v\) and \(v+u^2/v\) after squaring. Indeed the basis \((1,u+iv)/\sqrt v\) is reduced; among vectors outside the first direction, multiplier \(|n|=1\) on the second basis vector minimizes the norm, since \(|n|\ge2\) gives \(n^2v^2\ge v^2+u^2\). Thus
\[
 H(t)=\kappa\int_{-1/2}^{1/2}\min(t,b(u))\,du.
\]
In particular \(H(t)=\kappa t\) for \(t\le1\) and \(H(t)=1\) for \(t\ge T\). For \(t\le1\), \(U(t)=H(t)\) up to null boundaries, since two independent short vectors have covolume at least 1. For \(t\ge1\),
\[
 U(t)=H(t)-\kappa\int_{-1/2}^{1/2}
 \left[b(u)-\frac{2}{t+\sqrt{t^2-4u^2}}\right]_+du .
\]
This subtracts the domain where the reduced second vector is short.

Whenever at least two primitive directions are short, the ball contains a basis. So a proper cyclic mark cannot contain all the short directions in that case. If there is just one such direction, its chance of lying in a uniformly drawn cyclic index-\(p^m\) mark is \(c p^{-m}\), \(c=p/(p+1)\), by counting primitive covectors. Consequently the exact fixed-profile crossover at rescaled argument \(z\) is
\[
 f(z)=(p-1)\sum_{m\ge1}p^{-m}\{H(zp^m)-c p^{-m}U(zp^m)\}.
\]

## Exact phases and logarithms

For \(0\le\delta<1\) put
\[
 P(\delta)=\frac{p^\delta}{p}H(p^{1-\delta})
       +\frac{p^\delta}{p(p-1)}-\kappa\delta,
 \qquad
 C(\delta)=(p-1)c\sum_{k\ge1}p^{2(\delta-k)}
     \{\kappa p^{k-\delta}-U(p^{k-\delta})\}.
\]
The tails of the \(C\) series converge geometrically. Every bracket is nonnegative, and sufficiently large \(k\) give strictly positive brackets. For \(0<z\le1\), write \(\ell=\log_p(1/z)\), \(\delta=\{\ell\}\). The unmarked terms with \(m\le\lfloor\ell\rfloor\) contribute exactly \((p-1)z\kappa\lfloor\ell\rfloor\); after the first term above that cutoff the unmarked terms are all in the saturated range. The marked correction may be subtracted and added as the full linear sum \(c\kappa z\). Its residual is exactly \(z^2C(\delta)\), since the bracket vanishes when \(zp^m\le1\). Therefore
\[
 f(z)=z\{(p-1)(\kappa\ell+P(\delta))-c\kappa\}+z^2C(\delta).
\]

Now \(x=s^2\), \(L=\log_p(1/x)\), \(\delta=\{L\}\). In the tilted rank-two chart the lower exponent \(J\) is geometric with probabilities \(g p^{-2j}\), \(g=1-p^{-2}\): each hold at rank two has probability \(p^{-3}\) times the survival tilt \(p\). Hence \(A=E p^J=1+p^{-1}\), \(B=E Jp^J=A/(p-1)\), and \(V(s)=E f(xp^J)\). Define
\[
 M(L,\delta)=(p-1)\{\kappa(AL-B)+AP(\delta)\}-c\kappa A.
\]
Each \(J\le\lfloor L\rfloor\) contributes exactly \(g x^2 C(\delta)\) to the quadratic residual. The other terms form a bounded phase after division by \(g x^2\). Explicitly, for all \(0<x\le1\),
\[
 V(s)=xM(L,\delta)+g x^2\{(L+1-\delta)C(\delta)+W(\delta)\},
\]
where, with \(y_n=p^{n-\delta}\),
\[
 W(\delta)=\sum_{n\ge1}p^{2(\delta-n)}
 \left[f(y_n)-y_n\{(p-1)(\kappa(\delta-n)+P(\delta))-c\kappa\}\right].
\]
Since \(0\le f\le1\) and \(P\) is bounded, the tail is uniformly \(O_p(\sum_{n\ge1}(n+1)p^{-n})\). The coefficient of \(x^2 L\) is therefore the positive periodic function \(gC\). Rank two loses a log relative to higher rank because below squared radius 1 genuinely two-direction configurations do not exist, not because the tilted exponent tail is lighter.

## The first harmonic cannot vanish

For \(\widehat P(n)=\int_0^1P(\delta)e^{-2\pi in\delta}d\delta\) and \(n\ne0\), set \(\tau=2\pi n/\log p\). Periodizing the geometric sum and substituting \(t=p^{k-\delta}\) gives
\[
 \widehat P(n)=\frac1{\log p}\int_0^\infty
 (H(t)-\kappa t\,1_{t\le1}) t^{-2+i\tau}dt+\frac{\kappa}{2\pi in}.
\]
Insert the above formula for \(H\), integrate separately on \([1,b(u)]\) and \([b(u),\infty)\), and cancel the boundary term:
\[
 \widehat P(n)=\frac{\kappa}{\log p}\,
 \frac{\int_{-1/2}^{1/2} b(u)^{i\tau}du}{i\tau(1-i\tau)}.
\]
The numerator for \(n=1\) is an average over an arc of length \(2\pi\log T/\log p<\pi\). Its modulus is at least \(\cos(\pi\log T/\log p)>0\). The constant mode is \(\kappa(2+\log2-\tfrac32\log3)/\log p-\kappa/2\), from the same finite-part integral. The first-order periodic phase in \(V(s)/x\) thus survives averaging the mark and all lower exponents.

## Archive links and checks

The [mixed-monomial block renewal](https://github.com/eliottcassidy2000/math/commit/d8b1015a8f907f619710e76e852af82c526109c4) suggested retaining the exact terminal phase when summing a geometric depth; [stationary crown energy](https://github.com/eliottcassidy2000/math/commit/50b7d16cf068fcacabff8a5bf7629a1fc609a921) suggested summing disjoint equal-weight scale contributions before estimating the tail; the [Rule 30 Haar cocycle](https://github.com/eliottcassidy2000/math/commit/81a666db2cb9e5203f806438d6a8801619ff9248) suggested testing a residual spectral mode rather than inferring periodic variation from scaling alone. A numerical check using the displayed one-dimensional quadratures compared the original overshoot sum with the exact split formula at 100 arguments across primes 2, 3, 5, 7 and 11 (largest relative discrepancy \(6.4\times10^{-14}\) with 48 overshoots). The formulas and nonvanishing claim do not depend on that check.
