# Most growing Collatz phase profiles occur in five-tetrahedron representations

**PROVED, almost all, uniform growth.** Put \(R=2^k\le X^{1/21}\). An ordered compatible profile for \(X<N\le2X\) specifies four length-\(k\) shortcut-Collatz words for the half-centered tetrahedral indices; the fifth is uniquely determined. Write \(B_R(N)\) for the number of its \(R^4\) profiles without a positive five-term representation. Then
\[
 \frac1X\sum_{X<N\le2X}\frac{B_R(N)}{R^4}
 \ll_\epsilon X^{-1/6+\epsilon}R^{7/2}.
\]
The same right-hand side bounds the exceptional *proportion of targets* for each fixed choice of the first four words, uniformly in that choice. In particular:

* For \(R\asymp X^\eta\) dyadic with \(\eta<1/21\), almost every target realizes \(1-o(1)\) of its compatible profiles, with power savings in the missing fraction and in the number of targets discarded.
* For \(\eta<1/45\), almost every target realizes **every** compatible profile of that depth.

These are statements of existence, not equidistribution of representation counts, pointwise Pollock coverage, or Collatz descent.

## Uniform mixed-tuple estimate

Combine the [mixed itinerary argument](pollock_five_prescribed_collatz_itineraries_20261210.md) and the [growing common phase argument](pollock_five_growing_dyadic_phase_20261210.md). For a fixed ordered tuple \(c=(c_i)_{i=1}^5\bmod R\), put \(P=\lfloor X^{1/3}/R\rfloor\), \(U=P^{1-\delta}\), \(f(x)=4x^3-x\), \(G_i(y)=(f(Ry+c_i)-f(c_i))/R\), and \(M=(3N-\sum_i f(c_i))/R\) for targets in the compatible class.

The smooth major arc is uniform in the tuple. Indeed the stopped odd-modulus complete-sum product with its target phase is exactly that of \(f\) and target \(3N\), by \(Ry+c_i\mapsto x_i\) and a common reduced-numerator change. The dyadic normalized counts are one, since every \(G_i\) is a permutation at binary levels. The singular series and its tail therefore carry no tuple-dependent loss. Each of the five scaled polynomials \(G_i(Pt)/(R^2P^3)\) converges uniformly with its derivatives to \(4t^3\), since \(c_i/R\le1\); the target lies in a compact subinterval of the positive equal-coordinate range. One common smooth weight works. The zero-mode real integral is \(\gg P^2/R^2\). For \(q\le U\), \(|\beta|\le U/(qR^2P^3)\), every nonzero Poisson mode has linear oscillation \(\gg |h|P/q\) and polynomial perturbation \(O(U/q)\) in each fixed derivative. Thus the uniform nonzero-mode and tail estimates of the common-phase proof apply factor by factor.

Write \(S_i\) for the five resulting exponential sums. Their leading coefficients agree, so each has the same uniform minor-arc supremum \(O_\epsilon(P^{1+\epsilon}(R^2/U)^{1/4})\). Their eighth moments are \(O_\epsilon(P^{5+\epsilon}X^\epsilon)\): the fixed first difference leaves a quadratic, the fixed nonzero second difference leaves a linear polynomial, and the divisor bounds have arguments polynomial in \(X\) uniformly in \(R,c_i\). Take a supremum for one squared factor and Hölder for the other four to obtain
\[
 \int_{\mathfrak m}\Big|\prod_i S_i\Big|^2
 \ll_\epsilon P^{7+\epsilon}X^\epsilon R U^{-1/2}.
\]
Compare by Bessel with the squared major coefficient \(\gg P^4/R^4\). After choosing the internal \(\delta\) and divisor exponents small enough, the number of exceptions **for one tuple, within its compatible class** is \(O_\epsilon(X^{5/6+\epsilon}R^{5/2})\).

## Profile counting and the two depth thresholds

Fixing the first four words fixes four residues; summing the preceding bound over \(R\) possible fifth residues gives \(O_\epsilon(X^{5/6+\epsilon}R^{7/2})\) exceptions. The fifth residue is unique for each target since \(f\) is bijective mod \(R\); its branch word is the corresponding parity cylinder. Summing over \(R^4\) choices of the first four proves
\[
 \sum_N B_R(N)\ll_\epsilon X^{5/6+\epsilon}R^{15/2}.
\]
For example, if \(\eta<1/21\), take any \(0<\tau<(1/6-(7/2)\eta)/2\) and choose the internal \(\epsilon\) small enough. Markov then shows that all but \(O(X^{1-\tau})\) targets miss at most an \(X^{-\tau}\) fraction of profiles. Thus on those targets any set of profiles of relative size larger than \(X^{-\tau}\), even one chosen after seeing the target, contains a realizable profile. Requiring all profiles instead bounds the count of targets with any failure by the unnormalized sum; this is \(o(X)\) when \((15/2)\eta<1/6\).

**Boundary.** The main term is uniform one tuple at a time. The gap between the exponents \(1/21\) and \(1/45\) is the price of passing from a profile-density statement to a worst-profile statement by a union bound. An improvement here would need control of correlations or maximum minor coefficients across tuples, not changes to the odd local factors.
