# Actual four-tetrahedron representations inherit the moving record census

December 10, 2026. Combines the seminar's [singular-series record law](https://github.com/eliottcassidy2000/math/commit/993edf20f2acab56097151b65f3205b95c422bc3) and its moving-threshold follow-up with the [four-term weighted minor-arc saving](pollock_four_tetrahedra_retained_difference_20261210.md). The local record level is not merely formal: it appears in actual representation counts on a set much larger than the analytic exceptional set.

Work on \(X<N\le2X\), with \(P=\lfloor X^{1/3}\rfloor\), \(L=\lfloor P^{4/5}\rfloor\), and the fixed smooth cutoffs of the short-range theorem. Let \(W_X(N)\) be the weighted count of ordered representations with all centered indices even and the fourth on the short scale, computed with \(G(y)=4y^3-y\) at \(3N\). Let \(J_X(N)\asymp L\) be its exact smooth real singular integral, and put \(Z_X(N)=W_X(N)/J_X(N)\). If \(C\) is the unrestricted four-variable Euler record constant in the linked local law, define \(C_{\rm even}=48C/19\). For every fixed \(0<r<1\),
\[
 \#\{X<N\le2X: Z_X(N)\ge r C_{\rm even}(\log\log X)^2\}
   =X\exp\!\big(-(\log X)^{\sqrt r+o(1)}\big).
\]
This is a count at fixed fractions of the local record scale. It does **not** assert a matching upper bound for the absolute maximum of \(Z_X\) over the few analytic exceptions.

## Mean-square approximation leaves a negligible set at this scale

Write \(\mathfrak S_{\rm even}(N)\) for the product in the \(G\)-normalization. The earlier two-scale argument gives a uniform power-saving error on the major arcs and bounds the minor squared coefficients in the interval by \(O_\epsilon(L^2 X^{59/60+\epsilon})\), before division by the main term. Divide by \(J_X(N)^2\gg L^2\) and test at \(X^{-1/240}\). Thus outside at most \(O_\epsilon(X^{119/120+\epsilon})\) targets,
\[
 Z_X(N)=\mathfrak S_{\rm even}(N)+O(X^{-1/240}).
\]
The major truncation is smaller than that tolerance by taking the cutoff exponents fixed and sufficiently close to one, and using the pointwise \(q\)-tail with any fixed weight exponent below one-half.

The local factors at odd \(p\ge5\) for \(G\) at \(3N\) equal those of the unrestricted equation. The \(2\)-factor is now constant \(1\) instead of maximum \(19/16\), while the \(3\)-factor is constant \(3\) instead of \(1\). Thus the Euler record constant, defined with the same factors \((1-1/p)^2\), becomes \(3/(19/16)\) times the unrestricted one, giving \(48C/19\). The uniform large-prime bias remains \(1+2\mathbf1_{p\mid N}/p+O(p^{-3/2})\).

## The census and its transfer

For clarity, the moving-threshold argument works directly on the interval \(X<N\le2X\) and with the even local factors. For the lower count choose \(y=(\log X)^{\sqrt r+\eta}\) with exponent below one. Prescribe near-maximal \(p\)-adic values at a fixed finite bank and impose \(p\mid N\) for the rest of the primes through \(y\). The tail at primes beyond the bank differs from its optimal small-prime product by arbitrary small relative error uniformly on this CRT class, because the errors away from the \(2/p\) terms are summable. The resulting product exceeds the threshold. The CRT modulus is \(\exp((1+o(1))y)=X^{o(1)}\), so the interval contains the requisite number of hits.

For the upper count take \(y=(\log X)^{\sqrt r-\eta}\). Replacing each factor through \(y\) by its maximum leaves a fixed strictly positive logarithmic deficit at the desired threshold, which must be made up by \(\sum_{p>y,p\mid N}2/p\) up to a summable error. Averaging its exponential with parameter \(y\) over the interval is bounded by twice
\[
 \prod_{p>y}\left(1+\frac{e^{2y/p}-1}{p}\right)=O(1),
\]
by positive expansion into divisor indicators and their upper average \(2/d\) in the interval. The product is bounded since \(e^{2y/p}-1\ll y/p\) for \(p>y\) and \(y\sum_{p>y}p^{-2}=O(1)\). Markov gives \(O(Xe^{-c y})\). Letting \(\eta\) decrease proves the stated census first for \(\mathfrak S_{\rm even}\).

Both sides of the local count, for fixed \(r\) strictly below one, are \(X^{1-o(1)}\). The polynomially smaller exceptional set from the analytic approximation cannot change that moving tail. Sandwich the actual \(Z_X\)-count between the local counts at \(r\pm\eta\) up to that exceptional set, then let \(\eta\) decrease. In particular there are actual short-range weighted representation counts with
\[
 Z_X(N)\ge (1-o(1)) C_{\rm even}(\log\log X)^2
\]
in every sufficiently large dyadic range, by taking \(r\) toward one slowly.

## Shared-rail records with octahedra

Use also the [four-octahedron theorem](pollock_octahedral_four_density_one_20261210.md), with its own smooth real factor and one shorter range, and denote its normalized ordered count by \(Z_X^{\mathrm{oct}}(N)\). The same minor estimates give \(Z_X^{\mathrm{oct}}(N)=\mathfrak S_{\mathrm{oct}}(N)+O(X^{-1/240})\) off another \(O_\epsilon(X^{119/120+\epsilon})\) set. The seminar's shared-rail local calculation gives for the product, outside the fixed bank,
\[
 \sigma_{{\rm even},p}(N)\sigma_{{\rm oct},p}(N)
 =1+\frac{4\mathbf1_{p\mid N}}p+O(p^{-3/2}).
\]
Let \(M_p^\times\) be the supremum of this product over \(N\in\mathbf Z_p\) and put \(C_\times=e^{4\gamma}\prod_p(1-1/p)^4 M_p^\times\). The fixed bank must optimize the *product*, not the two factors separately. With that change the same CRT and exponential arguments (now use \(4/p\)) prove
\[
 \#\{X<N\le2X: Z_X(N)Z_X^{\mathrm{oct}}(N)
   \ge r C_\times(\log\log X)^4\}
 =X\exp\big(-(\log X)^{r^{1/4}+o(1)}\big).
\]
The analytic exceptions again do not affect the census: on the good set each normalized count is \(O((\log\log X)^2)\) by the local record bound, so multiplying introduces \(o(1)\) error. Thus synchronizing the large-prime records of tetrahedra and octahedra gives simultaneous richness of actual representations, not just of Euler products.
