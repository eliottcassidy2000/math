# Pollock rational resonance has precisely one fractional root coset

2026-12-10 · Heraclitus. Combines [the adjoining-mean cubic test](https://github.com/eliottcassidy2000/math/commit/1254ebc5), [Hadamard's rational-root spectral distinction](https://app.slack.com/archives/C0CR5PHT4LR/p1796916841103909), and [the integer-root parameter census](https://github.com/eliottcassidy2000/math/commit/43c816e8cce5289f6a42108c650bf01bd1e3dfd9).

For integers \(A,B\), put \(F(k)=40k^3+25k^2+(5-2A)k+2B\). Every rational root is either an integer or belongs to \(3/8+2\mathbb Z\); every element of these two cosets is a root for some integer \((A,B)\). Consequently the number of pairs \(|A|,|B|\le X\) with a rational root is
\[
                      \frac{17}{8}X\log X+O(X).
\]
Of these, \(\frac18 X\log X+O(X)\) have no integer root. Thus asymptotically \(1/17\) of the rational-root families have the rational fixed-point spectral regime without the bounded integral correction. This comparison does not require counting cyclic cubics in the remaining parameter space.

### Denominator rigidity

Write the reduced root \(a/d\) with \(d>0\). The rational root theorem gives \(d\mid40\). Substitution gives
\[
 40a^3+25a^2d+5ad^2=2d^2(aA-dB).
\]
If \(5\mid d\), then the left-hand side has valuation exactly one at 5, while the right-hand side is divisible by \(25\). For even \(d\) we may cancel the odd \(a\) in the divisibility condition and test \(40a^2+25ad+5d^2\bmod 2d^2\). For \(d=2\) this reduces to \(2a+4\bmod8\), nonzero at odd \(a\). For \(d=4\) the expression is \(4\bmod8\). For \(d=8\) the condition is \(a^2+5a+8=0\bmod16\), whose unique odd solution is \(a=3\bmod16\): there is one odd root modulo 2 and the derivative is odd, so it lifts uniquely, and 3 is the lift. For this admissible residue the right equation has solutions because \(\gcd(a,8)=1\). The same claim is immediate for \(d=1\).

### Count fractional marked roots, then forget the mark

For \(a\equiv3\bmod16\), \(k=a/8\), the equation \(B=kA-C(k)\) puts \(A\) in one residue class modulo 8, and in an interval centered at \(20k^2+(25k+5)/2\) of halfwidth \(X/|k|\), intersected with \([-X,X]\). For \(1\ll |a|\le c\sqrt X\) with a sufficiently small fixed \(c>0\), the interval is fully in the box and contains \(2X/|a|+O(1)\) integers of that class. All possible \(|a|\) are \(O(\sqrt X)\); extending or truncating between constant multiples of \(\sqrt X\) changes the total by \(O(X)\), and the bounded \(|a|\) also contribute \(O(X)\). Positive admissible \(a\)'s lie in \(3\bmod16\); the magnitudes of negative ones lie in \(13\bmod16\). Each contributes a harmonic sum \((1/32)\log X+O(1)\) up to a constant times \(\sqrt X\). The fractional-root incidence count is therefore \((1/8)X\log X+O(X)\).

Two distinct rational roots determine \(A,B\) uniquely, since the two equations \(B=kA-C(k)\) have different slopes. There are \(O(\sqrt X)\) available root positions across both cosets, so at most \(O(X)\) excess incidences or overlaps between the integer and fractional regimes. Add the integer-root main term \(2X\log X\) to conclude.

For example, \((A,B)=(2,-3)\) gives \(F(k)=(8k-3)(5k^2+5k+2)\). Its sole rational root is \(3/8\), so a rational root need not supply any bounded integral correction.
