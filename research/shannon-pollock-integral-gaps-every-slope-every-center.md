# Deeply split integral gaps at every even corner slope

In the split-center chart, call Q represented if Q=x²+3y² for integral x,y of the same parity. Call it positive in the chart if some such pair satisfies |x|<a and |y|<3a. This extends [the deep-split missing shell](https://github.com/eliottcassidy2000/math/blob/06fae1c1da124037db41f4cfb27ad6a28af44825/research/pollock-near-ceiling-integral-shell-deep-split-obstructions.md) from one special deficit and one chosen center progression to every even slope and every sufficiently large center.

**Theorem.** Fix any positive even t, any positive integer K, and any integer M whose prime divisors are all 1 mod 3. For every sufficiently large positive integer a, there are K distinct represented norms Q divisible by M with
```
28a²−Q = 2at − c,
```
where c>t² is bounded by a constant depending only on t,K,M. None has a positive representative in the chart. The K intercepts can be held fixed on each class of a modulo M.

Write x=a−u, y=3a−v and u=t−9v; then c=u²+3v² and x,y have equal parity since t is even. Choose v negative. This gives c>t², and the quadratic formula gives an actual integer representation. For each p^e||M choose a square root s of −3 modulo p^e with 9−s a unit; one sign always works since p does not divide 18. Then
```
x+s y = (1+3s)a−t+(9−s)v .
```
For each fixed a modulo M, solve x+s y=0 at every p^e using CRT. Pick the K largest strictly negative representatives of that class for v. The corresponding c are distinct because (t−9v)²+3v² strictly increases as v moves down the negative integers. Also |v|≤KM. This is a uniform construction in a; no choice of an especially favorable center is needed.

If a positive representation existed, reflect its x,y into the nonnegative quadrant and write u'=a−x', v'=3a−y'. These satisfy 1≤u'≤a and 1≤v'≤3a. Put t'=u'+9v', c'=u'²+3v'². Then
```
D = 2at'−c' ≥ at',          c' ≤ (t')².
```
For D=2at−c this forces t'≤2t, hence c'≤4t². Taking a larger than (4t²+(t+9KM)²+3(KM)²)/2 ensures 2a(t−t')=c−c' can hold only if t'=t. But then c=c'≤t², contrary to the construction. The same bound makes the deficits positive. These are chart obstructions, not failures of Pollock representations in a different chart.

The useful split is geometric and arithmetic: a signed wall-distance pair can use the same norm and congruence rules as the positive corner while sitting outside the positive region. CRT is used to solve for the wall coordinate v rather than for the center a. Thus the finite wheel determines an available exterior representative without constraining which center we test.
