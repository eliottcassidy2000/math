# Sparse primes suffice for the Pollock denominator obstruction

Fix any \(0<B<4\sqrt e\). There is a \(\delta=\delta(B)>0\) such that, for all sufficiently large \(Y\):

* If at most \(Y^\delta\) odd primes up to \(Y\) are missing from the support of \(m\), every rational solution to
  \[
  a^2+b^2+c^2=3m^2+1,\qquad abc=m^3
  \]
  has least common denominator \(D\gg_B mY^{B/2}\).
* There is a single set of \(O_B(Y^{1-2\delta}\log Y)\) odd primes up to \(Y\) that suffices in place of the whole primorial, for **every** \(m\) divisible by their product. In particular one can choose unbounded \(m\) with \(\log m\ll_B Y^{1-\delta}\), with integral solutions at every completion, yet with
  \[
  D\gg_B m(\log m)^{B/(2(1-\delta))}
  \]
  if a rational solution exists. Thus sparsification improves the logarithmic exponent corresponding to a fixed choice of \(B\) in the dense construction. No claim is made that it exceeds \(2\sqrt e\).

## Force many witnesses even for a small discriminant

This extends [Parmenides's use of Pollack's multiplicity bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796926927985849) and [the offset congruence](https://github.com/eliottcassidy2000/math/commit/6a8b5c09). For large \(m\) the latter assigns each rational solution integers \(s,r\) with \(0<s\asymp D/m\), \(|r|<0.4s\), and \(\Delta=2r^2-s^2<0\). For every odd prime \(q\mid m\), one of the three offset numerators is zero mod \(q\); the squared difference of the other two equals \(\Delta\bmod q\). In particular \(q\) is not a Legendre nonresidue prime for \(\Delta\).

Choose \(\varepsilon>0\) with \(B(1/(4\sqrt e)+\varepsilon)<1\). For each negative integer \(\Delta\) with \(|\Delta|\le Y^B/8\), let \(Q\) be the lcm of the primitive quadratic conductor and \(2\operatorname{rad}(|\Delta|)\). Then \(Q\) is even, \(Q\le 8|\Delta|\le Y^B\), and the induced character agrees with \((\Delta/q)\) at all odd primes, including zero values. Multiply \(Q\) by a power of two to obtain \(Q'\in(Y^B/2,Y^B]\). The induced character is still nonprincipal since reduction on unit groups is surjective. Crucially, this padding does not change **any** prime character value, while making the modulus comparable to a fixed power of \(Y\).

[Pollack, Theorem 1.1](https://www.pollack-math.net/hudson.pdf), applies to arbitrary, not necessarily primitive or cubefree, moduli. It gives \(>(Q')^{\kappa(\varepsilon)}\) nonresidue primes at most \((Q')^{1/(4\sqrt e)+\varepsilon}\le Y\). Choosing \(0<\delta<\min(B\kappa(\varepsilon),1)/4\) makes this at least \(Y^{2\delta}\) for large \(Y\), uniformly over all such \(\Delta\). This handles bounded and growing discriminants by the same argument. If the support of \(m\) omits at most \(Y^\delta\) odd primes, at least one forbidden prime must divide \(m\), an impossibility. Thus \(|\Delta|>Y^B/8\); since \(|\Delta|\le s^2\), the claimed bound follows.

## Replace the primorial by a simultaneous hitting set

There are at most \(Y^B\) discriminants under consideration. At each step, among all odd primes up to \(Y\), some prime hits at least a \(Y^{2\delta-1}\) fraction of the remaining discriminants: count their incidences with nonresidue primes and use the trivial bound of \(Y\) on the number of primes. Remove all the discriminants it hits and repeat. After \(\lceil (B+1)Y^{1-2\delta}\log Y\rceil\) steps fewer than one remain, by \((1-x)^t\le e^{-xt}\). The smallest prime at each tie gives a deterministic construction by finite Legendre tests. Its product \(H_Y\) satisfies \(\log H_Y=O_B(Y^{1-2\delta}\log^2 Y)\ll_B Y^{1-\delta}\). Every multiple has the same obstruction to \(|\Delta|\le Y^B/8\).

To get an unbounded sequence with local solubility, multiply \(H_Y\) by the product of primes below 101 and by \(2^{\lceil\log Y\rceil}\). At any prime dividing \(m\), take \(b=m\) and solve
\[
 A^2-(2m^2+1)A+m^4=0,\qquad a=\sqrt A,\quad c=m^2/a.
\]
The unit root \(A\equiv1\bmod p\) is simple, and is a square for odd \(p\); at \(2\), the same root is \(1\bmod8\) since \(m\) is even. At every other prime \(p\ge101\), the product \(m^3\) is a unit and the [large-prime integral criterion](https://github.com/eliottcassidy2000/math/commit/96ca5ccd) applies. Over the reals the larger root \(A\) is positive. As in [the outlier transfer](https://github.com/eliottcassidy2000/math/commit/746d4472), unmarked five-root rational points have denominator at least a constant times \(\min(M^2/m^3,mY^{B/2})\). Taking a multiple of four \(M\gg m^2Y^{B/4}\) retains the full bound. Neither the marked nor unmarked statement asserts a failure of the rational Hasse principle.
