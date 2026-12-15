# Forced disagreements in the actual \(6k\pm1\) prime orientations

**PROVED using the cited analytic inputs.** Fix \(7/12<\tau<1\) and
\(0<\eta<1\). For all sufficiently large \(X\), every interval
\([X,X+X^\tau]\) contains at least
\[
                 X^\tau\exp(-(\log X)^\eta)                         \tag{1}
\]
pairwise disjoint packets of \(U+1\) consecutive primes, where
\(U=\lfloor c_{\tau,\eta}\log\log X\rfloor\) for a positive constant.
On each packet, simultaneously for **all** \(1\le u\le U\),

* every actual \(u\)-gap window fails the required test
  \(D^{u-1}g\equiv1\bmod3\),
* any reconstruction passing the test has at least one incorrect
  orientation in each such window, and
* any reconstruction on the same ordered bins that also avoids
  multiples of 5 is impossible, even if it could change every sign.

Here \(p_i=6k_i-1+2z_i\), \(z_i\in\{0,1\}\), \(g_i=(p_{i+1}-p_i)/2\),
and \(D\) denotes adjacent absolute differences. The test is necessary
throughout the terminal cone in the
[direct 6 to 4 to 3 to 2 branch](gilbreath-six-collatz.md). This allows
arbitrary seeds and even a different \(u\le U\) at each test internal
to a packet. The count has exponent \(\tau-o(1)\). No positive fraction
of the primes is claimed.

## The obstruction in a single bin

Take consecutive primes all \(7\bmod30\). Then \(z_i=1\),
\(k_i\equiv1\bmod5\). The other choice \(6k_i-1=p_i-2\) is divisible
by 5. Every true half-gap is divisible by 15. Absolute differences
preserve divisibility, so every interior apex is zero modulo 3.
The same argument works at \(23\bmod30\), with every sign 0 and the
alternative \(p_i+2\) divisible by 5. Above 7 the forbidden alternatives
are composite. No twin-prime assumption enters.

A reconstruction passing all depth-\(u\) tests must change at least
\(\lfloor(U+1)/(u+1)\rfloor\) signs per packet by disjointness.
In [Collatz parity coordinates](gilbreath-six-collatz.md) a string
of ones has seed \(-1\bmod 2^u\). A string of zeros has seed \(0\bmod
2^u\). Their continuations along the two constant itineraries are
excluded by the mod-three test, and the other lifts are excluded by
the factor 5. This works in both directions. The factor 5 comes
from the retained prime bins.

## Producing many packets at every location

Use the [short-interval progression estimate, equation (1)](gilbreath-growing-depth-local-gcd.md)
at exponent \(\tau\), with \(v>0\) and the exceptional prime \(B\)
or \(B=1\) as there. We may assume \((B,30)=1\) for large \(X\).
Indeed any exceptional real primitive conductor must eventually exceed
each fixed bound, and its largest prime factor then does too. The
2-part divides 8 and the odd part is squarefree.

Put \(L=\log X,\ x=\lceil X/30\rceil,\ H=\lfloor X^\tau/120\rfloor\)
and take \(\mathcal A=[x,x+H)\cap\mathbb Z\).
Choose \(0<\delta<\min(1/20,\eta/6)\), \(k=\lfloor L^\delta\rfloor\)
and \(k\) distinct primes \(p_i'\in(k,k^2]\). Use
\[
             L_i(n)=30n+b_i,\qquad b_i=30p_i'+7 .
\]
The forms are admissible. The primes dividing 30 never divide
a form. For each other prime up to \(k\), choose \(30n+7\equiv0\)
so that no form vanishes. Larger primes have more classes than forms.
All images lie in the requested interval.

Apply [Maynard, Theorem 3.1 including the consecutive clause](https://compositio.nl/Content/prize2018_maynard.pdf#page=4)
with all primes, \(\alpha=1\), and \(0<\theta<\min(v,\tau)/2\).
The integer progression hypotheses follow by rounding, with summed
error \(O(x^\theta)\). For the prime hypothesis, restricting \(n\)
to \(a\bmod q\) counts primes in \([30x+b_i,30(x+H)+b_i)\)
in the class \(30a+b_i\bmod 30q\). For \((30a+b_i,q)=1\)
this class is reduced. The normalizing factor is
\(\varphi(30q)/\varphi(30)\). We have \(30q\le X^v\)
for \(q\le x^\theta\) at large \(X\), and \(30q\) is coprime to \(B\)
when \(q\) is.

The cited estimate applies with base \(\lceil X\rceil\) and length
\(30H\). It gives total error \(O(X^\tau e^{-c L^{1/4}})\).
Replacing its integral by the count for the unrestricted form uses
modulus 30 and costs at most a further logarithmic factor in the error,
by \(\varphi(30q)\ge\varphi(30)\varphi(q)\). These errors suffice
since \(k^2\log L=o(L^{1/4})\). The unrestricted form count is
asymptotic to \(30H/(\varphi(30)L)\), so density parameter \(1/4\)
works. The common slope is fixed, \(k\le(\log x)^{1/5}\), and
\(b_i\le(\log x)/k^2\) for large \(X\).

The theorem supplies at least
\[
              \gg H(\log x)^{-k}\exp(-Ck^5)
\]
choices of \(n\) with a string of \(\gg\log k\) consecutive primes
among the forms. Fix \(c_{\tau,\eta}\) small enough and retain
\(U+1\) consecutive hits per choice. Two selected packets that share
a prime have starting parameters differing by at most \(k^2\), by
the form of the shifts. Greedy extraction thus loses at most a factor
\(2k^2+1\). As \(k\log L+k^5+\log k=o(L^\eta)\), this proves (1).
Replacing 7 by 23 gives the other constant orientation. The two
families can be combined since they use different residues. ∎

## Quantifiers and the remaining obstruction

Fix any finite \(u\). A decoder continuing on the actual bins to
arbitrarily large primes must reject or disagree, independently of
its starting state. More uniformly, a block starting at a prime \(P\)
and ending at \(Y\) cannot agree throughout if
\[
 Y\ge 3P,\qquad Y\ge \exp\exp(C_{\tau,\eta}u),\qquad
 Y\ge Y_0(\tau,\eta).
\]
Apply the theorem at \(X=Y/2\) and enlarge \(C_{\tau,\eta}\) to absorb
rounding. The threshold is not evaluated numerically.

For the anchored wall, the [earlier timing bound](gilbreath-three-decreases.md)
gives \(s\gg_\epsilon N^{1-\epsilon}\) at a hypothetical first failure.
Its terminal block ending at \(Y=q_{N+1}\) contains all primes in
\([X,X+X^\tau]\) with \(X=Y-2Y^\tau\) for large \(N\), using minimum
spacing and \(Y\asymp N\log N\). Any proposed reconstruction at the
tested depths therefore needs \(N^{\tau-o(1)}\) or more changes, or
is impossible if it respects the 5 test. This strengthens the obstruction
at shallow entrances by counting errors and forbidding repairs. It does
**not** extend the order of the prior lower bound on \(u\). A deeper
window can cover a packet and still include arbitrary outside heights.
