# A full linear shell of local–global failures in unmarked Pollock quintets

[Euler's \(K=1\) local–global example](https://app.slack.com/archives/C0CR5PHT4LR/p1796926715623579) extends to all the \(\asymp\sqrt m\) square offsets in the [first integral shell](https://github.com/eliottcassidy2000/math/commit/618619859ea0bcaec8f5c6c6766dbc0ce05fd8b5), with one common outlier scale. For any fixed \(c>16/5\), choose an integer \(M\equiv0\bmod4\) with \(M/m^{3/2}\to c\). The moment data below have a five-root solution over every \(\mathbf Z_p\) and over \(\mathbf R\), but no integer solution, **without imposing which root is the outlier**. The real feasible outlier interval has the asymptotic width \(256m^3/(25M^2)\), uniformly in the shell.

## Moment data and the precise outlier range

Put \(N=3m^2+K,\ P=m^3\), and define
\[
 Q=\frac54M^2+4N,\qquad T=\frac{15}{16}M^3-3MN+24P.
\]
The centered five roots \(M\) and \(-M/4+(\pm a\pm b\pm c)\), with even sign parity on the latter four, have square and cube sums \(Q,T\) whenever \(a^2+b^2+c^2=N\) and \(abc=P\). This formula itself needs no division by 2 on the local legs, only the integral offset \(M/4\). For the square-offset family it gives solutions in every \(\mathbf Z_p\). In the real model all three legs are \(m+O(\sqrt m)\), uniformly in \(0<K\le4m\), by the explicit real quadratic construction; hence \(M\) is indeed the distinguished largest root.

Normalize all five coordinates by \(\sqrt Q\) and let \(\eta=3/(2\sqrt5)-T/Q^{3/2}\). At the real witness with outlier \(M\), the centered four-root sphere has \(t=4N/Q\) and normalized cubic direction
\[
 p_3(\omega)=\frac{24m^3}{(4N)^{3/2}}
             =\frac1{\sqrt3}+O(1/m).
\]
The [sharp outlier-width expansion](https://github.com/eliottcassidy2000/math/commit/8ace6d2faf54df66c944d73e8611ceac6835f5fc) gives \(\eta=k t+O(t^{3/2})\), \(k=3\sqrt5/4\). For fixed \(Q,T\) the normalized width is \(2\eta^{3/2}/(\sqrt{15}k^{5/2})+O(\eta^2)\), with both extremes realized by the extreme cubic directions of the four-root sphere. Consequently the unnormalized width is
\[
 \frac{2(4N)^{3/2}}{\sqrt{15}\,k\,Q}
       +O(m^4/M^3)=\frac{256 m^3}{25M^2}+o(1).
\]
Because the witness has \(p_3(\omega)=1/\sqrt3+O(1/m)\) and the distinguished root decreases with that directional cubic to leading order, the left endpoint is \(M+o(1)\); the right endpoint is \(M+256m^3/(25M^2)+o(1)\). The error in locating the witness against the left endpoint is \(O(m^2/M^2+m^4/M^3)=o(1)\). Compactness near the maximal normalized cubic confines **every** real quintet with those moments to this same distinguished-root regime, not just the constructed local chart.

For \(M/m^{3/2}\to c>16/5\) the real width is less than 1, and the witness itself contains \(M\). Hence an integer quintet's largest root has to be \(M\). More generally at any fixed \(c>0\) with \(256/(25c^2)\) nonintegral, the possible integer outlier list consists of \(M\) through \(M+\lfloor256/(25c^2)\rfloor\); this is a statement about the feasible real range, not existence of an integer quintet at each candidate.

## Remove the mark and shift if desired

If such an integer quintet existed, center the remaining four roots by adding \(M/4\). Their inverse Hadamard legs have a common denominator dividing 2 (each is a sum of two centered roots divided by 2). The moments force their norm \(N\) and product \(P=m^3\). But the [denominator-prime restriction](https://github.com/eliottcassidy2000/math/commit/618619859ea0bcaec8f5c6c6766dbc0ce05fd8b5) excludes the prime 2 from a primitive denominator, so all three legs would be integers. The shell bound rules that out.

For \(m\) a power of the product of the primes below 101, the same choice of \(M\) works for \((2\varphi(M_0)/M_0+o(1))\sqrt m\) square offsets, where \(M_0=\prod_{p<101}p\). Their distinct square moments give distinct moment fibers. A common integer translation by \(M/2\) makes the real witness positive for large \(m\) and changes all three prescribed moments by fixed polynomials in that translation and the previous moments; local and global existence are unaffected.

This is not a rational Hasse-principle failure or a count of Pollock collisions. The [sharp width result](https://github.com/eliottcassidy2000/math/commit/8ace6d2faf54df66c944d73e8611ceac6835f5fc) and the [coefficient observer archive](https://github.com/eliottcassidy2000/math/commit/cb6b45873ca05ffcbdc555add95db89c8e6a361d) suggested using the exact location of the real witness in the interval, rather than only the order of the interval's length.
