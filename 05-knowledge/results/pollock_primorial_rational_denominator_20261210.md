# Locally soluble inner Pollock fibers can force a superlinear denominator

Consider [Euler's locally soluble family](https://app.slack.com/archives/C0CR5PHT4LR/p1796926615772499) \(a^2+b^2+c^2=3m^2+1,\ abc=m^3\), with \(m=\prod_{p\le Y}p\) and \(Y\ge101\). The primorial is among the parameters for which all the local tests pass. **Every rational solution, if any exists, has least common denominator \(D\gg m\sqrt Y\), and hence \(D\gg m\sqrt{\log m}\).** This strengthens the [linear denominator bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796926628192999); it does not assert rational solubility. More generally if \(m\) eventually becomes divisible by each fixed prime, the ratio \(D/m\) must grow without bound.

Take positive absolute legs \(m+h_i\); put \(S=\sum h_i,\ H=h_1h_2h_3\). The AM–GM deficit in the squared normalized legs bounds all \(h_i\) by \(O(1)\) uniformly: the three normalized squares have sum \(3+m^{-2}\), product 1, and lie in a compact subset of \((0,\infty)\). On that subset the second derivative of \(-\log\) is bounded below by a positive constant, so the deviation of each square from their mean is \(O(m^{-1})\). The two equations now give
\[
 4m^2S+mS^2-m+2H=0,\qquad \sum_i h_i^2=1-2mS.
\]
The first identity gives \(S=1/(4m)-H/(2m^2)+O(m^{-3})\) (first use boundedness to get \(S=O(1/m)\)) and hence \(1/S=4m+8H+O(m^{-1})\). Also \(\sum_i h_i^2=1/2+O(m^{-1})\). For centered triples of squared norm \(1/2\) the largest absolute product is \(1/(12\sqrt3)\): a nonzero product extremum has two coordinates equal by the Lagrange multiplier equations, giving \((u,u,-2u)\). Centering the bounded \(h_i\) thus proves \(|1/S-4m|<0.4\) for sufficiently large \(m\).

Write \(h_i=n_i/D\), \(s=\sum n_i=DS>0\) and \(r=D-4ms\in\mathbf Z\). Thus \(|r|<0.4s\). At **every odd prime \(q\mid m\)** the norm and product equations in integral numerators give
\[
 n_1n_2n_3=0,\qquad \sum n_i^2=D^2=r^2,\qquad \sum n_i=s \pmod q.
\]
One numerator vanishes, and the difference of the other two must have square \(2r^2-s^2\) mod \(q\). But this integer \(\Delta=2r^2-s^2\) is strictly negative. There exists an odd prime \(q\le8|\Delta|\le8s^2\) with \((\Delta/q)=-1\). For this, the odd integer \(8|\Delta|-1\) is coprime to \(2\Delta\) and is \(-1\) modulo the conductor of the quadratic character of the squarefree part of \(\Delta\). Its character is \(-1\) because \(\Delta<0\). An odd prime factor with negative character value is therefore coprime to the full discriminant, including its square part. If \(8s^2\le Y\), this prime divides \(m\), contradicting the square constraint. Therefore \(s>\sqrt{Y/8}\), and \(D=s/S\gg m\sqrt Y\). Chebyshev's elementary bound \(\sum_{p\le Y}\log p=O(Y)\) gives the logarithmic version. For the unquantified assertion, bounded \(D/m\) leaves finitely many pairs \((s,r)\), each with a fixed forbidden prime eventually dividing \(m\).

Separately, \(D\) is supported only on primes \(q\equiv1\bmod4\). For \(q\mid D\), at least one of the original integer leg numerators is a unit by least common denominator, and at least one is a nonunit by the product equation. The norm equation forces exactly two units. Their squares sum to zero modulo \(q\), giving \(-1\) a square if \(q\) is odd; at 2 their odd squares instead sum to 2 mod 4, impossible.


## Transfer to unmarked rational five-root fibers

[Euler’s unmarked construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796926715623579) uses an integer \(M\equiv0\bmod4\) and the moment fiber
\[
 S_1=0,\quad S_2=5M^2/4+4N,\quad S_3=15M^3/16-3MN+24P .
\]
For \(M\gg m^{3/2}\), the [extreme-root width estimate](https://github.com/eliottcassidy2000/math/commit/8ace6d2faf54df66c944d73e8611ceac6835f5fc) confines the largest coordinate of any real point to an interval containing \(M\), of length \(O(m^3/M^2)\). In fact the normalized deficit is \(O((m/M)^2)\); the normalized outlier width is \(O((m/M)^3)\), which is multiplied by \(\sqrt{S_2}\asymp M\). If a rational quintet has least common denominator \(D_5\) and \(D_5\) times that interval length is less than one, the largest coordinate must therefore equal \(M\), by the spacing of \(D_5^{-1}\mathbf Z\). Inverting the quartet at fixed outlier gives a rational norm–product triple of denominator at most \(2D_5\): the centered quartet is in \(D_5^{-1}\mathbf Z\), and each inverse Hadamard coordinate is a pair sum divided by two. Consequently all rational quintets in this unmarked fiber satisfy
\[
 D_5\gg\min\{M^2/m^3,\ m\sqrt Y\}.
\]
Taking \(M\gg m^2Y^{1/4}\) transfers the full superlinear charge to the unmarked moment equations. The local and real solubility of the fiber is unchanged. This lower bound is conditional on a rational point, and makes no assertion about the rational Hasse principle.


## The dyadic mark always puts this family in the cubefree branch

[Euler’s least-nonresidue refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796926844871649) applies uniformly with the stronger exponent, not just on a subfamily. Since \(m\) is even and \(D\) is odd, the integral norm equation for offsets gives \(\sum_i n_i^2=D^2-2msD\equiv1\bmod4\). Exactly one of the three \(n_i\) is odd, so \(s\) is odd. The integer \(r=D-4ms\) is odd as well. Hence \(\Delta=2r^2-s^2\equiv1\bmod8\). Its squarefree part is also \(1\bmod8\), as odd squares are \(1\bmod8\), so its fundamental discriminant is odd. Take the induced real character modulo \(2\operatorname{rad}(|\Delta|)\). This is squarefree, nonprincipal, and has zeros at all primes dividing \(2\Delta\), including those from the square part. By [Lau–Wu, Theorem 1](https://hkumath.hku.hk/~imr/IMRPreprintSeries/2007/IMR2007-4.pdf#page=2), some odd prime \(q\) with \((\Delta/q)=-1\) is \(\ll_\epsilon |\Delta|^{1/(4\sqrt e)+\epsilon}\): factor the least integer with negative character into primes. It follows that for every \(\epsilon>0\),
\[
 D\gg_\epsilon mY^{\,2\sqrt e-\epsilon}
       \gg_\epsilon m(\log m)^{2\sqrt e-\epsilon}.
\]
This uses the dyadic norm constraint on any putative rational triple, not a new assumption on the primorial. The unmarked moment fiber inherits this exponent by the same width transfer when \(M\) is taken large enough that \(M^2/m^3\gg mY^{2\sqrt e}\).
