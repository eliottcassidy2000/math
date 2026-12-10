# The square-root edge of the first integral Pollock norm shell is sharp

For \(m\ge1\), let \(K_{\min}(m)\) be the least positive increment \(K\) for which
\[
abc=m^3,\qquad a^2+b^2+c^2=3m^2+K
\]
has an integer solution (set it to infinity if the set is empty). Recent work [located the edge at \(4m-O(\sqrt m)\)](https://github.com/eliottcassidy2000/math/commit/618619859ea0bcaec8f5c6c6766dbc0ce05fd8b5) and constructed infinitely many triples at \(4m+1\). The **negative square-root correction is sharp**:
\[
K_{\min}(m)\ \ge\ 4m-\frac{4}{3\sqrt3}\sqrt m-O(1),
\qquad
\liminf_{m\to\infty}\frac{K_{\min}(m)-4m}{\sqrt m}
  =-\frac{4}{3\sqrt3}.
\]
An explicit infinite family below \(4m\) is given below. It works even along a sequence of \(m\)'s divisible by any fixed finite set of primes.

## Uniform lower bound

Take positive legs by absolute value. It suffices to consider \(K\le4m+1\). Normalizing squared legs by \(m^2\), their product is one and their sum is \(3+O(1/m)\). Thus writing the leg deviations as \(h_i=a_i-m\) gives \(h_i=O(\sqrt m)\) uniformly. One proof first confines the normalized squared legs to a compact positive interval by their product and bounded sum, then applies the strictly positive curvature of \(t-1-\log t\) there: its total equals \(K/m^2\). This gives a bound on every squared deviation and hence on every leg deviation.

Put \(s=\sum h_i\) and \(T=h_1h_2h_3\). AM–GM gives \(s\ge1\) for unequal positive integral legs. Combining the norm and product equations gives the exact identity
\[
K=4ms+s^2+\frac{2T}{m}.
\]
Since \(T=O(m^{3/2})\) and \(K\le4m+1\), eventually \(s=1\). Now write \(u_i=h_i-1/3\), and put \(Q=\sum u_i^2=K-2m-1/3\le2m+2/3\). Then
\[
T=\frac1{27}-\frac Q6+u_1u_2u_3,
\qquad
u_1u_2u_3\ge-\frac{Q^{3/2}}{3\sqrt6}\quad(\sum u_i=0).
\]
The last constant is exact: extremizing the cubic on the circle gives two equal coordinates (subtract two stationarity equations), and the minimum is the pattern \((v,v,-2v)\). Substitution in the exact identity gives the claimed coefficient \(4/(3\sqrt3)\). Enlarge the absolute additive constant for the finitely many small \(m\).

## A family attaining the square-root correction

For an integer \(k\ge1\), put \(r=k(k+1)\) and set
\[
\begin{aligned}
m&=3r(3k+1)(3k+2)=27r^2+6r,\\
a&=27r^2,\qquad
b=k(3k+2)^3,\qquad c=(k+1)(3k+1)^3 .
\end{aligned}
\]
Direct factorization gives \(abc=m^3\). The offsets are exactly
\[
(h_1,h_2,h_3)=\bigl(-6r,\ k(3k+2),\ (k+1)(3k+1)\bigr).
\]
They sum to 1 and their product is \(-2rm\), whence \(K=4m+1-4r\). As \(m\sim27r^2\), this attains the sharp correction. The explicit triple has \(K=4m-(4/(3\sqrt3))\sqrt m+13/9+O(m^{-1/2})\); no universal constant-order term is claimed. Taking \(k\) a multiple of a fixed modulus enforces that modulus on \(m\). At \(k=5\) the triple is \((24300,24565,24576)\) for \(m=24480\) and \(K=97801\).

The construction was found by comparing the first near-minimum **integer** fibers: one negative deviation and two nearby positive ones, with the positive legs of shape \(k(3k+2)^3\) and \((k+1)(3k+1)^3\). The leading continuous product bound alone would not have supplied the arithmetic family.

## Transfer to the unmarked integer quintic section

As in [Euler's unmarked embedding](https://app.slack.com/archives/C0CR5PHT4LR/p1796926715623579), choose an outlier \(M\) divisible by 4 with \(M\) sufficiently large compared to \(m^{3/2}\). The centered moment target
\[
(0,\ 5M^2/4+4(3m^2+K),\ 15M^3/16-3M(3m^2+K)+24m^3)
\]
is produced by the quartet \(-M/4+(\pm a\pm b\pm c)\) with even sign parity, together with \(M\). For \(K=O(m)\) the positive real norm-product solution gives the target an extremal-root shell of width \(O(m^3/M^2)\) in the largest entry; the [outlier estimate](https://github.com/eliottcassidy2000/math/commit/8ace6d2faf54df66c944d73e8611ceac6835f5fc) then forces the largest integer entry to be exactly \(M\). The inverse quartet gives half-integer norm-product legs. They must in fact be integers: three integer numerator squares summing to a multiple of 4 are all even, so no reduced common denominator 2 is possible. Hence in the \(K=O(m)\) range the integral norm-shell threshold transfers to this genuinely unmarked three-moment section, including the attaining family.

This supplies a sharp threshold on these special norm-product and unmarked moment sections, not a counterexample to the five-tetrahedral-number conjecture. The earlier locally soluble square offsets below the threshold remain examples of a local/integer mismatch; the new result determines the square-root edge of the integer obstruction, rather than just adding more locally soluble offsets.

~~~js
for(let k=1n;k<=1000n;k++){
 const r=k*(k+1n),m=27n*r*r+6n*r;
 const a=27n*r*r,b=k*(3n*k+2n)**3n,c=(k+1n)*(3n*k+1n)**3n;
 if(a*b*c!==m**3n||a*a+b*b+c*c-3n*m*m!==4n*m+1n-4n*r||a+b+c!==3n*m+1n)
  throw Error("shell identity");
}
~~~

Three fresh archive draws: [April's corrected tournament truncation and fast exact enumeration](https://github.com/eliottcassidy2000/math/commit/ff5e2080649b4536725cf95fce6ea1e244c4a092) suggested enumerating the thin exact near-minimum layer rather than a huge ambient box; [July's signed moment-ladder cancellation](https://github.com/eliottcassidy2000/math/commit/eb365f33823562e249ac53b0e32b43e9775f7301) suggested subtracting the mean before extremizing the product; [November's physical norm replay](https://github.com/eliottcassidy2000/math/commit/efc8ecdc90085798b3237938d954f0f5d352d5b5) suggested demanding an exact positive arithmetic family at the continuous threshold.
