# The wild \(p\)-phase clock controls the entire local density
2026-12-10. Follow-up to the Petersen cubic supports, Euler's onto tables and Gauss's cubic density renewal. This is a local theorem for a general odd prime \(p\), not a claim about positive integer representations.

Let \(p\) be odd, \(a_1,\ldots,a_n\in\mathbf Z_p\setminus\{0\}\), and let \(\mu\) be the law of \(F=\sum_i a_i X_i^p\) for independent Haar \(X_i\in\mathbf Z_p\). Put \(v_i=v_p(a_i)\). For a primitive additive character of conductor \(m\), its Fourier coefficient vanishes **exactly** when there is an \(i\) with
\[
m=v_i+1+pj,\qquad j\ge0.
\]
There are no extra cancellations depending on the numerator of the character.

* Haar iff the valuations include each of \(0,1,\dots,p-1\).
* A finite residue table determines the entire density iff the valuations meet all \(p\) phases modulo \(p\). In that case write \(b_r\) for the least valuation congruent to \(r\); the least sufficient depth is \(\max(0,\max_r(b_r+1-p))\). Depth zero means Haar.
* If a phase is absent, the exact \(L^2\)-Sobolev range is \(s<n/p-1/2\), with conductor \(m\) weighted by \(p^{2sm}\). This includes negative \(s\) in the distribution sense.
* If \(n<p\), the density belongs to \(L^q\) for \(1\le q<p/(p-n)\), but not at equality or above.
* If \(n>p\) and some phase is absent, the continuous density has **exact Hölder exponent \(n/p-1\) at zero**, for the metric \(|t-u|_p\). It is globally Hölder at that exponent.
* At the critical \(n=p\), the density is essentially bounded iff \(F=0\) has no primitive \(\mathbf Z_p\)-solution (at least one unit coordinate). Otherwise along nonzero \(t\to0\) it is \(g(0)v_p(t)/p+O(1)\), where \(g(0)>0\) is a finite primitive fibre mass defined below.

## Proof of the Fourier clock

A unit \(X\) in a fixed residue class mod \(p\) maps under \(X\mapsto X^p\) to Haar on one coset mod \(p^2\). Indeed at digit \(k\ge1\), replacing \(X\) by \(X+p^k z\) increments its power by \(p^{k+1}X^{p-1}z\bmod p^{k+2}\); the higher terms vanish at this precision since \(p\) is odd. For a unit coefficient and character conductor \(j\), the single-rail integral is \(1\) for \(j\le0\), zero for \(j=1\) (where the power is the identity), and nonzero for \(j=2\). At \(j=2\) it is the average of \(p\) roots of unity with exponent representatives distinct mod \(p\); a rational linear relation at a primitive \(p^2\)-th root is a multiple of \(1+T^p+\cdots+T^{(p-1)p}\), which would be constant across each exponent fibre mod \(p\). For \(j\ge3\) the unit contribution is zero; the nonunit contribution is \(1/p\) times the integral at \(j-p\) with the same unit numerator. Apply this with \(j=m-v_i\) and multiply the independent factors. On every unblocked sufficiently high band all coefficient magnitudes are between positive constants times \(p^{-nm/p}\): the bounded base factors at conductor 2 range over a finite nonzero set. There are \(p^m-p^{m-1}\) frequencies on the band. The geometric series of their squared weighted magnitudes gives the stated threshold; an absent phase supplies infinitely many whole nonzero bands. The last nonzero band when all phases are met is the stated depth.

## Primitive-fibre renewal and the sharp real exponents

Take \(L=\max_i v_i+2\). The law restricted to vectors with at least one unit has a nonnegative density \(g\) constant on cosets mod \(p^L\), by conditioning on one unit coordinate and all remaining coordinates. Explicitly its value at a residue \(t\) is \(p^L\Pr(F\equiv t\bmod p^L,\;\exists\,i:X_i\text{ a unit})\). Thus \(g(0)>0\) iff a primitive zero exists: given a primitive congruence solution, vary its unit coordinate in its residue class to lift to zero. The all-nonunit event rescales the whole problem, with probability \(p^{-n}\) and output scale factor \(p^p\). Iteration gives the exact density for nonzero \(t\):
\[
f(t)=\sum_{j=0}^{\lfloor v_p(t)/p\rfloor}p^{(p-n)j}g(t/p^{pj}).
\]
It is a density because the discarded all-deep recursion has mass tending to zero. If \(n<p\), this gives the shellwise upper bound \(O(p^{(p-n)v_p(t)/p})\). For sharpness pick one fixed positive-measure ball bounded away from zero on which \(g\) is positive, shrinking it so its valuation is constant. Its dilates by \(p^{pj}\) are disjoint and each contributes a lower bound proportional to \(p^{(q(p-n)-p)j}\) to the \(L^q\) integral. At \(n=p\), all terms except a bounded number are literally \(g(0)\) on each high shell. This proves the critical formula and the essential boundedness test.

When \(n>p\), extend the series to zero by uniform convergence. If \(t,u\) agree mod \(p^m\), each term through \(j\le(m-L)/p\) agrees, including its support condition, while the tail is \(O(p^{-(n-p)m/p})\). For sharpness, absence of a phase implies that \(f\) cannot be constant on \(p^L\mathbf Z_p\): if it were, it would be locally constant everywhere at one finite depth, since outside that ball only a uniformly bounded number of terms occur. Choose \(y\in p^L\mathbf Z_p\) with \(f(y)\ne f(0)\). At \(p^{pk}y\) and zero, the first \(k\) renewal steps agree exactly. The difference is \(p^{(p-n)k}(f(y)-f(0))\), which rules out every larger exponent.

## Cubes and the five surviving Petersen supports

For \((0,1,2)\), density is identically one. For \((0,0,1)\), the primitive zero residue uses two cancelling unit residues (two ordered signs) and exactly one choice of the third trit for each; \(g(0)=9(2/27)=2/3\). The mod-9 computation suffices for this residue because every primitive vector in that fibre has a unit in a valuation-zero coordinate, giving uniform lift beyond mod 9. When all valuations are zero and the repeated unit class is normalized to 1, a third class 4 gives the same \(g(0)=2/3\), while a third class 2 gives \(g(0)=4/3\) from two additional primitive sign triples. This recovers the different singular spikes without changing onto support. The five globally local-universal supports on \(\{1,2,3,6,18\}\) split into three Haar supports and two logarithmically spiking supports at 3, \(\{1,2,3\}\) and \(\{1,2,6\}\). All the tilted three-slot cubic charts missing a phase have sharp Sobolev endpoint \(s=1/2\), regardless of the coefficient-dependent spike height.
