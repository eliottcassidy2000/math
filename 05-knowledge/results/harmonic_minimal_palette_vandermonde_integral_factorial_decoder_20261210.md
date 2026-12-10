# One more seed level reads the whole simplex, but its integral price is a factorial quotient

December 10, 2026. The [first adjustable-palette blind layer](harmonic_minimal_palette_blind_space_vandermonde_exterior_20261210.md) is the space of Vandermonde simplices. Here is an exact decoder using just one more distinct level, and the full Smith price of any integer decoder for this layer. In the five-type simplex case the price is **24**, forced in every coordinate rather than merely in a determinant.

Use \(\ell\ge3\) old levels, set \(r=\ell+2\), \(m=r-1\), and let \(n\ge r\) be the number of types. The first blind contact degree is \(Q=\binom r2\). Fix an anchor \(a\). Write
\[
 P=\sum_{\substack{T\subset[n]\setminus\{a\}\\|T|=m}}
                 c_T \Delta_{\{a\}\cup T}.
\]
Orient each minor consistently; signs below are known and harmless. The anchor basis is **integral**: if \(P\) has integer monomial coefficients then each \(c_T\) is an integer. Set \(x_a=0\). Each anchored minor becomes, up to sign, \((\prod_{i\in T}x_i)\Delta_T\), and its monomials have exact support \(T\), with coefficients \(\pm1\). A single monomial on that support reads \(c_T\) integrally.

Let \(\mathcal G\) be the map on this lattice that records gradients at integer seed coordinates with at most \(m=\ell+1\) distinct levels. It has full rational rank, and a finite subfamily already has **all** nonzero Smith factors equal to
\[
 \boxed{\quad D_r=\frac{\prod_{j=0}^{r-1}j!}{\operatorname{lcm}(1,2,\ldots,r-1)}.\quad}
\]
In fact every ordinary gradient reading at **any** integer tuple, even with no palette restriction, is divisible by \(D_r\). Thus \(D_r\) is intrinsic to the integral gradient scale, not wasted precision from the particular pattern. For \(r=5\), \(D_5=288/12=24\); for \(r=6\) it is \(34560/60=576\). Its prime divisors are exactly the primes below \(m\): \(\operatorname{lcm}(1,\ldots,m)\) divides \(m!\), and any \(p<m\) also occurs in \((m-1)!\); if \(m\) is prime its single occurrence cancels. This matches the obstruction that fewer than \(m\) distinct residues are available modulo those primes.

## Universal divisibility, with no divisions in the readout

The change from powers to falling factorials gives the determinant identity
\[
 \Delta_r(x)=\pm\left(\prod_{j=0}^{m}j!\right)
              \det\left[\binom{x_i}{j}\right]_{i=1,\ldots,r;\,j=0,\ldots,m}.
\]
Ordinary binomial polynomials are integer-valued at all integers. By differentiating \((1+z)^x\) in \(x\),
\[
 \frac{d}{dx}\binom{x}{j}
   =\sum_{k=1}^{j}\frac{(-1)^{k-1}}{k}\binom{x}{j-k}.
\]
Multiplying by \(\operatorname{lcm}(1,\ldots,m)\) clears every derivative entry integrally. A gradient differentiates only one row of the determinant, proving the claimed divisibility for all integer probes.

## One more level and an anchor isolate each coordinate

Fix an \((m-1)\)-set \(U\) of nonanchor types and \(j\in\{0,\ldots,m-1\}\). Give the selected types the distinct levels \(\{0,\ldots,m-1\}\setminus\{j\}\), and give every other type, including the anchor, level \(j\). For each root \(i\notin U\cup\{a\}\), the reading \(\partial_iP\) isolates \(c_{U\cup\{i\}}\). Any term not involving the root differentiates to zero; a different term involving both root and anchor necessarily misses a selected type and therefore has at least three copies of level \(j\). Its Vandermonde has several simultaneously vanishing factors, so its derivative also vanishes.

In the isolated minor, the remaining \(m\) coordinates (after omitting the root) are exactly \(0,\ldots,m-1\). The resulting signed root multiplier is
\[
 \left(\prod_{k=0}^{m-1}k!\right) f_m'(j),
 \qquad f_m(x)=x(x-1)\cdots(x-m+1)=m!\binom{x}{m}.
\]
As \(j=0,\ldots,m-1\) varies, the binomial evaluation matrix \([\binom{j}{k}]_{0\le j,k<m}\) is integral unit triangular. Thus the gcd of these signed multipliers is the gcd of the binomial coefficients of \((\prod_{k<m}k!)f_m'\), which by the derivative formula are \(\pm(\prod_{k\le m}k!)/k\) for \(1\le k\le m\). Their gcd is precisely \(D_r\). Bézout combination of the \(m\) root reports recovers \(D_r c_T\) integrally. Since all integer readings are divisible by \(D_r\), the row lattice of this finite readout is exactly \(D_r\) times the full dual lattice, proving the Smith claim.

For physical seed probabilities, divide the integer levels by \(m-1\) and clear the known common denominator \((m-1)^{Q-1}\) of the gradient. The Smith assertion concerns the retained **integer** frame; allowing arithmetic denominators need not preserve that frame.

## Number of pinned patterns and the tetrahedral cover at five types

Each choice of \(U\) yields all coefficients with \(T\supset U\) at once, via different indexed roots. To use fewer choices, take any family of \((m-1)\)-sets hitting every \(m\)-set by containment, and run just the \(m\) repeated-level patterns for each member. For \(\ell=3\), \(m=4\), these are triples hitting all four-subsets. Thus optimizing this particular diagonal stencil up to the factor of \(m\) is exactly the classical tetrahedron-cover problem (the complement is a \(K_4^{(3)}\)-free system). No optimum is asserted for other possible stencils. The full family already uses \(O_\ell(n^{\ell})\) patterns, the dimension count's order since there are \(\binom{n-1}{\ell+1}\) independent modes and only \(n\) rooted scalars per pattern.

This is separate from the [Euler-value repair](harmonic_boolean_root_optimal_euler_value_repair_20261210.md) of the original Boolean Smith lattice. Values repair an integral defect without changing the rational kernel; one extra palette level removes the rational simplex defect, but the arithmetic of the derivative forces a new, explicitly measured common divisor.
