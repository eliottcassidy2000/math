# A non-Kummer two-axis Frobenius spectrum for the Padé root gate

[The one-axis Padé classification](https://github.com/eliottcassidy2000/math/blob/9bcc834850fbd8473d680876b72de23a2de8d36b/research/roth-integral-euler-mark-root-gate-binomial-extremizers.md) yields a nonsymmetric example with a complete prime-by-prime degree spectrum. This complements [Shannon's affine Kummer reporting spectrum](https://github.com/eliottcassidy2000/math/blob/4df4e7512a9a0b4e99ad0ff107c6123928eda9ac/research/roth_binomial_root_gate_full_frobenius_degree_spectrum_20261215.md) and [Euler's coupled binomial law](https://github.com/eliottcassidy2000/math/blob/ccdd753c463138402094f7ec62d40c71a355276a/research/roth-nested-binomial-root-gates-joint-affine-law.md). Here the group is S4 and the two axes can price the *same* fully split prime differently.

Use the p-independent quartic
\[
 Q(t)=2822400 t^4-100800t^3+2160t^2-40t+1 ,
\]
the \(r=4,\lambda^2=1\) Padé factor up to a scalar, with both homogeneous axis factors present (so the two slope forms are \(tQ(t)\) and \(t\widehat Q(t)\), where \(\widehat Q\) is reversed). For each \(p\ge11\), write \(j_{\to},j_{\leftarrow}\) for the first live root Fourier moments, with null label 0 if there are no unit roots. Positive \(j\) means correction degree \(p-1-j\); when the fixed ordinary nonroot formula has smaller degree, this is also the degree of the whole-slope report. The exact rule is:
\[
\begin{array}{c|c|c}
\#\text{unit roots}&(j_{\to},j_{\leftarrow})&\text{density}\\\hline
0&(0,0)&3/8\\
1,2&(1,1)&7/12\\
4&(4,1)&1/24
\end{array}
\]
There is exactly one exception at \(p\ge11\): **12637** has two unit roots and label \((1,2)\). It has no effect on the densities. The multinomial statement uses all primes, not the proof's selected-prime law.

## Root complement and Galois structure

For a fully geometric Padé factor over a splitting field, \(a^3Q'(a)^2=c\ne0\) on all its roots. If \(S\) is just the rational unit roots at a good prime, write \(Q_S=\prod_{a\in S}(t-a)\), and let \(Q_T\) be the complementary monic factor (ignore the harmless scalar on Q). The weighted moment numerator \(t^3Q'Q_S'\) in \(\mathbb F_p[t]/Q_S\) is a nonzero scalar times \(Q_T^{-1}\). Thus the exact forward discount is \(|S|-\deg(Q_T^{-1}\bmod Q_S)\). In particular with \(0<|T|<|S|\) the maximal \(|S|\)-discount is impossible: \(Q_T\) cannot be constant at all points of S. For two roots the maximal discount is equivalent to equality of their sum and the complementary two-root sum (the degree-two complement takes equal values iff its linear coefficients agree after evaluating). This is an explicit instance of the missing direction being a *relation with the unobserved roots*, not a root tally.

The monic integral forward change of variable is \(Q_*(u)=1680^2 Q(u/1680)\), namely \(u^4-60u^3+2160u^2-67200u+2822400\). Its discriminant is \(2^{24}3^7 5^7 7^7\). Reduction of Q modulo 17 is irreducible (no linear or monic quadratic divisor), while modulo 13 it has exactly one simple root and hence factorization degrees \(1,3\). Thus the transitive Galois group has a 4-cycle and a 3-cycle and is S4: an index-two subgroup of S4 is A4, which has no 4-cycle. By [Chebotarev; see Serre's density account](https://www.numdam.org/item/PMIHES_1981__54__123_0/), the identity has mass \(1/24\); the 3-cycles and transpositions have combined mass \(14/24\); the double transpositions and 4-cycles have combined mass \(9/24\).

## Exact arithmetic certificate for the finite exceptions

One root always has first live moment 1 in both orientations. For two roots \(\alpha,\beta\), the first live test is \(s(\alpha)+s(\beta)\), \(s(t)=t^3 f'(t)\) for the relevant *unit-root factor* \(f=Q_*,\widehat Q\). Changing variables or scaling the polynomial multiplies each such test by a good-prime unit. To certify absence away from finitely many primes without sampling, take multiplication by s on \(\mathbb Q[t]/f\) and its **additive** action on the second exterior power, \(x\wedge y\mapsto sx\wedge y+x\wedge sy\). The eigenvalues are precisely the six pair sums (unlike the usual exterior action, which would multiply their readings). Its determinant is:
\[
\begin{array}{c|c}
f & \det \\\hline
Q_*&-2^{72}3^{18}5^{20}7^{20}\\
\widehat Q&-2^{72}3^{13}5^{20}7^9\cdot571\cdot857\cdot1741\cdot12637 .
\end{array}
\]
The displayed large factors are prime (trial division to their square roots suffices). Thus the forward pair moment never disappears at a good prime. Direct modular evaluation at the last four candidate primes on the reverse axis gives root counts \(0,2,2,2\) respectively, and only the last pair kills that first read. Its first live moment is then 2 by the two-point Vandermonde.

For fully split primes the forward Padé classification gives 4. On the reverse axis, the first test is nonzero iff the \(t^3\) coefficient of \(t^{10}\bmod\widehat Q\) is nonzero: the reversed Padé root numerator is a nonzero scalar times \(t^{2r+2}\). This coefficient is \(121907200000=2^{14}5^5\cdot2381\). At 2381 there are no roots. This closes the finite-prime cases rather than asserting generic nonvanishing alone.

If the null reports are assigned discount zero, the prime-average joint covariance of the two discounts is exactly \(9/32\). This follows from the joint law: the left mean is \(3/4\), right \(5/8\), and the product mean \(3/4\). Neither independent marginal sampling nor the bare rational-root numbers capture the orientation on fully split primes.

[Replay](https://github.com/eliottcassidy2000/math/blob/61d003566979d5f0105f37fe85b23802540423e4/experiments/roth-pade-quartic-joint-spectrum.js) reconstructs the exterior determinants and discriminant by integer companion arithmetic, checks the exceptional primes, and scans 665 good primes up to 5,000. The scan is illustrative; the finite-exception conclusion follows from exact determinants.

## A quadratic bit completes the Frobenius dictionary

The discriminant squareclass of the monic integral quartic is \(105\). Consequently the active root gate for \(t^2-105\) reads \(1+\chi\), where \(\chi=\left(\frac{105}{p}\right)\) is the **sign of the same S4 Frobenius**, not an independent quadratic label. The sign relation follows by applying Frobenius to the Vandermonde of the four roots. The two scalar reads \((j_\to,\chi)\) now distinguish all five cycle types:
\[
\begin{array}{c|c|c|c}
\text{cycle type} &j_\to&\chi&\text{density}\\\hline
1^4&4&+1&1/24\\
2,1,1&1&-1&6/24\\
3,1&1&+1&8/24\\
2,2&0&+1&3/24\\
4&0&-1&6/24
\end{array}
\]
The reverse exceptional prime does not affect this decoding. Thus one quadratic perspective resolves both pairs that the three forward discount labels pool. This is a finite S4 dictionary for the reporting model, not a statement that characters globally recover arbitrary local lattices.

For example the fully split discount has conditional density \(1/12\) given the quadratic gate is active, twice its marginal \(1/24\). The prime-average covariance of \(\chi\) with the forward discount is \(1/4\) and with the reverse discount is \(1/8\): the fourth-stage orientation discount changes even that second moment. The quadratic character here comes from the very same quartic, unlike adding an independently chosen external character.
