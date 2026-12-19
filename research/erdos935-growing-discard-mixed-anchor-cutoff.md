# A quantitative mixed-anchor cutoff with growing discard

The [bounded-discard two-anchor exclusion](https://github.com/eliottcassidy2000/math/blob/047423ebe62714a18417e6c95d3c98a1a807d222/research/erdos935-shared-remainder-one-no-local-obstruction.md#cross-degree-anchor-rigidity-the-finite-modulus-answer-is-not-the-global-answer) persists for a growing discard factor. Let a fixed block of width k have two distinct sites at distance h>0 written as n+i=A u^d and n+j=B v^e, with fixed d,e≥2 and max(d,e)≥3. Uniformly for positive coefficients and roots, put M=max(2,A,B,h). Then
```
log(2+n) ≪_(d,e,k) M^E,
E=8 e² d³ if e≥3 and d=2,
E=8 d² e³ if d≥3 and e=2,
E=8 d² e² min(d,e) if both d,e≥3.
```
Equivalently E=8d²e² min(d,e) in all three cases. In particular, the maximum of the two coefficient sizes is ≫(log n)^(1/E) at large starts. This is a complement to the stronger same-degree binomial estimates: it needs no common comparison degree.

## Keep the binomial nonmonic

Apply [Bérczes–Evertse–Győry, Theorem 2.1](https://publi.math.unideb.hu/paper/1797/download/10_5486_PMD_2013_5748.pdf#page=4) over Q with S consisting only of the archimedean place. The binomial A T^d+h has simple roots since h≠0, and the equation f(u)=B v^e has coefficient logarithmic height log M. If e≥3, the theorem gives log max(u,v) ≪_(d,e) M^(8e²d³). Interchanging the two sites gives B T^e−h=A u^d and bound M^(8d²e³) if d≥3. Use the smaller available exponent. In particular the polynomial degree can be two as long as the power on the other side is at least three. There is no need to make the polynomial monic via multiplying by A^(d−1), which would inflate the height input.

## Convert to a discard bound

At threshold r, let Q be the ratio of the total product to its r-full part, and a_i the sitewise factor from prime exponents below r. The bounded small-prime seam gives ∏a_i≪_(k,r)Q. If a site is missing a comparison degree d|r (all its retained exponents are divisible by d), it has the form a_i u^d. Thus for a mixed-anchor pair the above theorem yields
```
Q ≫ (log n)^(1/E).
```
At threshold 15 the cubic/quintic case gives E=5400. Hence those two missing-degree sites are excluded whenever Q=o((log n)^(1/5400)), not just for bounded Q. The result applies more generally to any two assigned power representations, irrespective of how the coefficients were obtained; the special discard implication does require that they are the sitewise discarded factors. It excludes a marked stratum only and does not bound the discard at every start.
