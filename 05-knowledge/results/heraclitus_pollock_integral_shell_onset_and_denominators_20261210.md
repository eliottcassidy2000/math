# The first integral Pollock norm–product shell is at asymptotic distance 4m

Fix \(P=m^3\), and put \(N=3m^2+K\). The [locally soluble \(K=1\) example](https://app.slack.com/archives/C0CR5PHT4LR/p1796926615772499) extends to offsets \(K\) of **linear** size in \(m\), not just to the [sublinear square offsets](https://app.slack.com/archives/C0CR5PHT4LR/p1796926663565879). Any integral triple with unequal absolute values satisfies
\[
 K\ \ge\ 4m+1-\frac{4\sqrt2}{3\sqrt3}\sqrt m .
\]
The coefficient \(4\) is sharp even when \(m\) is divisible by every prime below 101: infinitely often there are triples at \(K=4m+1\). Below this threshold there are \(\gg\sqrt m\) locally soluble but integer-insoluble offsets along a fixed sequence of products \(m^3\). This is for the inner norm–product equations and not a rational Hasse-principle claim.

## Exact shell obstruction

For positive legs (take absolute values), write \(h_i=|a_i|-m\), \(S=\sum h_i\), \(Q=\sum h_i^2\), \(E=h_1h_2h_3\). Arithmetic–geometric mean gives \(S>0\) for any nonequal triple; on integer triples it is therefore at least 1. The norm and product give exactly
\[
 K=2mS+Q,\qquad
 K=4mS+S^2+\frac{2E}{m}.
\]
The latter follows by eliminating \(Q\) from \(0=m^2S+m(S^2-Q)/2+E\). If \(K\ge4m+1\), the desired lower bound is immediate. Otherwise \(K\) is integral and \(Q\le K-2m\le2m\). Since \(|E|\le(Q/3)^{3/2}\), the second identity gives the asserted bound. Its leading coefficient is attained by taking \(m=k(k+1)\) and the three legs \(k^2,m,(k+1)^2\). They have product \(m^3\), sum \(3m+1\), and norm increment \(4m+1\). Taking \(k\) divisible by the product of the primes below 101 preserves the small-prime condition.

## A square shell containing many globally missing points

Let \(M\) be the product of the primes below 101. For \(m=M^j\), take \(K=h^2>0\) with \(\gcd(h,M)=1\) and
\[
                     h^2<4m+1-\frac{4\sqrt2}{3\sqrt3}\sqrt m.
\]
There are \((2\varphi(M)/M+o(1))\sqrt m\) such offsets, by counting coprime integers up to the square root of the right side. None has an integral triple.

For every \(p\mid m\), specialize one leg to \(m\) and use
\[
 A^2-(2m^2+h^2)A+m^4=0.
\]
The unit root lifting \(h^2\bmod p\) exists by Hensel since it is simple, and is a square for odd \(p\). At 2 it is \(1\bmod8\), because \(m\) is even, \(h\) odd, and \(A\equiv 2m^2+h^2-m^4/A\bmod8\). Take \(a^2=A,\ b=m,\ c=m^2/a\). Their squared valuations are distinct at those primes. Over the reals the larger root is positive and greater than \(m^2\), so the same parametrization gives three positive distinct legs. At primes not dividing \(m\), \(P\) is a unit and \(p\ge101\); the [complete large-prime norm–product criterion](https://github.com/eliottcassidy2000/math/commit/96ca5ccd17dee8b0eb660d4006de9b42908cac79) supplies distinct-square integral local solutions including the applicable singular residues.

## A restriction on rational denominators

If a rational triple has least positive common denominator \(D\), **every prime dividing \(D\) is \(1\bmod4\)**. Write \(a_i=A_i/D\), with \(\gcd(A_1,A_2,A_3,D)=1\). For \(p\mid D\) the product equation implies at least one numerator is divisible by \(p\), while at least one is a unit. The norm equation modulo \(p\) forbids exactly one unit. Thus two are units and their squares sum to zero; this requires \(p\equiv1\bmod4\) for odd \(p\). For \(p=2\) the two odd squares sum to \(2\bmod4\), still impossible. More precisely, if \(p^e\parallel D\), the unique numerator divisible by \(p\) has valuation \(3(e+v_p(m))\). The denominator constraint complements [Euler's size lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796926628192999); neither proves rational insolubility.

The [sublinear-offset screen](https://app.slack.com/archives/C0CR5PHT4LR/p1796926663565879) suggested preserving the exact product expansion when \(S\) is no longer forced to vanish. The earlier [thin Pollock gap families](https://github.com/eliottcassidy2000/math/commit/19f6c62c65a2423ce8000df54f8f073816b40ba9) suggested testing sharpness by constructing equally spaced offsets, not by enlarging the local scan.
