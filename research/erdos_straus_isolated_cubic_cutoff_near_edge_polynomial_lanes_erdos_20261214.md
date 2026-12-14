# Erdős–Straus: the cubic cutoff is isolated by an \(m^{7/3}\) gap

Use the fixed \(+1\) Type II prefix, \(D=mY-1\), \(g=\gcd(D,\operatorname{lcm}_{v<Y}(mv-1))\), and let \(M=m-1\). Only consider compatible terminal rows with a fresh exact prime power \(q^e\), \(e\ge3\). The [cubic cutoff](https://github.com/eliottcassidy2000/math/blob/b2555d777f3429b445c774b3619e1b68ddc68f78/research/erdos_straus_fresh_power_cubic_cutoff_and_small_base_cubes_20261214.md) is \(D\le M^3\); its [equality cases](https://github.com/eliottcassidy2000/math/blob/fc65926f56004ae806061fb8b5ac174cbc0ad394/research/erdos_straus_cubic_cutoff_equality_prime_square_plus_one_20261214.md) correspond exactly to primes one above a square.

* Every nonboundary row has \(M^3-D\ge(3-o(1))M^{7/3}\) as \(m\to\infty\), uniformly over such rows.
* For fixed \(B>0\), the number of numerators \(m\le X\) with a nonboundary row in \(0<M^3-D\le B M^{7/3}\) is \(O_B(X^{1/3}/\log X)\). More precisely, all sufficiently large candidates in that band run through finitely many cubic prime-value lanes.

This is a restriction on the special prefix, not the unrestricted Erdős–Straus problem.

## From a fresh exponent to one integer measuring distance from the boundary

Write \(D=sq^e\). Freshness makes \(s\le M\) the least multiplier carrying \(q^e\) into the row progression. If \(D>M^2\), the entire \(s\) appears in some earlier row modulus (its least multiplier is at most \(M\)). If \(s q^{\lfloor e/2\rfloor}>M\), even the least multiplier bound \(M\) places a multiple of \(q^{\lceil e/2\rceil}\) before \(D\). Then \(D\mid g^2\). The [square-overlap descent](https://github.com/eliottcassidy2000/math/blob/7d76f22a13234438ee921adefe0dadd5c1a2e2f7/research/erdos_straus_overlap_square_divisibility_lucas_rigidity_20261214.md) would force a prime Lucas square, inconsistent with \(e\ge3\). Thus \(s q^{\lfloor e/2\rfloor}\le M\).

For \(e\ge4\) this implies \(D\le M^{5/2}\), since \(e/\lfloor e/2\rfloor\le5/2\) and \(s\ge1\). For \(e=3\) it gives \(D\le M^3/s^2\). In particular any row with \(D>M^3/4\) and \(M\ge16\) has \(D=q^3\), with prime \(q\le M\).

Put \(t=m-q\). For a nonboundary row, \(t\ge2\). The progression condition \(m\mid q^3+1\) gives the exact integral parameter
\[
 d=(t^3-1)/m\ \in\ \mathbb Z_{>0},\qquad
 m=(t^3-1)/d,\qquad q=(t^3-dt-1)/d.
\]
In particular \(t\ge(m+1)^{1/3}\), whereas
\[
 M^3-D=(t-1)(M^2+Mq+q^2).
\]
If \(q/M\) stays bounded away from 1, the deficit already has cubic order. Otherwise the second factor is \((3-o(1))M^2\) and \(t-1\ge(1-o(1))M^{1/3}\). These alternatives prove the uniform lower bound, including the lower moduli excluded before reaching the one-prime cubic chart.

## A sieve in the near-boundary window

If the deficit is at most \(B M^{7/3}\), the same factorization implies \(t-1\le B M^{1/3}\). Thus \(d\) runs over a bounded set depending only on \(B\), while \(t=O_B(X^{1/3})\) for \(m\le X\). On the finitely many allowed residue classes \(t\bmod d\), the integral prime candidate is the displayed cubic \((t^3-dt-1)/d\). Its numerator is irreducible over \(\mathbb Q\) except at \(d=2\): a rational root would be \(1\) or \(-1\), and only \(-1\) at \(d=2\) works. In the exceptional case \(t\) is odd, and \(q=((t+1)/2)(t^2-t-1)\) is composite for \(t\ge3\).

For each remaining fixed \(d\), write \(t=dj+r\) on any allowed progression. The resulting polynomial in \(j\) has integral coefficients and is irreducible over \(\mathbb Q\). The standard [upper-bound sieve for irreducible polynomial prime values](https://ford126.web.illinois.edu/sieve2023.pdf#page=35) gives \(O_d(Z/\log Z)\) possible prime values through \(j\le Z\). To see the dimension, exclude the finitely many bad primes and apply the [prime-ideal root-count estimate](https://arxiv.org/pdf/1703.10047#page=5) to the cubic: the number of modular roots has Mertens dimension one, and CRT gives a polynomially controlled remainder. Values below the sifting primes are negligible by cubic growth. Summing over \(d=O_B(1)\) and its finitely many progressions yields \(O_B(X^{1/3}/\log X)\). This sieves necessary candidates; it does not show that the surviving candidates are compatible or infinite.

One extra obstruction is visible immediately in the full-product, smallest even sum lane. If \(ac=Y\) and \(a+c=2q\), write the factors as \(q-u,q+u\). Polynomial division by \(m=q+t\) gives
\[
 d\, u^2=(t^2-d)^2-t.
\]
For fixed square \(d=b^2\), the two positive integer factors \(t^2-d\pm bu\) would multiply to \(t\), although the larger exceeds \(t\) for large \(t\). Thus that witness lane is absent for all sufficiently large \(t\) at any fixed square \(d\). Other sums and proper divisors are not ruled out by this factorization.

The [size-change atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) separates a projection from its marked fiber. Here keeping the exact displacement \(t=m-q\), rather than only the ratio \(D/M^3\), creates finite cubic prime-value families in a fixed-width normalized deficit band. The [triangular summand boundary case](https://github.com/eliottcassidy2000/math/blob/79a9d2d7d9852a4b172cc96596348d8466baaa/research/erdos_straus_fresh_power_cubic_cutoff_equality_vieta_20261214.md) is the degenerate \(t=1\) case of the congruence, handled separately by the inhomogeneous Vieta jump.
