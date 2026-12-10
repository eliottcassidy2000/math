# Everywhere-local, arbitrarily sparse global images in every odd prime-power degree
December 10, 2026. The [shifted cube control](https://github.com/eliottcassidy2000/math/commit/ff69c37608bd8fee0520d76992d2f25300529e2c) has a uniform extension across degrees. The key finite-field issue is a **regular representation of zero** when no two coefficient cosets agree.

Let \(p\) be odd, \(e=p^a\), \(a\ge1\), and \(R\ge0\). Use \(e\) variables and the diagonal form
\[
 F_R(x)=2^{eR}x_0^e+\sum_{j=1}^{e-1}p^j x_j^e .
\]
It is onto modulo **every** positive integer and sends independent Haar inputs over \(\mathbb Z_p\) to Haar output. But its set of values on nonnegative integers has upper density at most
\[
 \boxed{\;\Gamma(1+1/e)^e/(2^R p^{(e-1)/2})\; }.
\]
The same upper-density bound holds relative to every \(p\)-adic residue class, uniformly for its modulus \(m=o(X^{1/e})\) when counting values up to \(X\). Thus arbitrary thinning in the positive region is possible in every one of these fixed degrees, with no loss of any congruence.

## Local universality, including zero

At \(p\), the unit factor \(2^{eR}\) can be removed by the measure-preserving input change \(x_0\mapsto2^Rx_0\). The shifts \(0,\ldots,e-1\) partition the output digits modulo \(e\), and \(\gcd(e,p-1)=1\). The [constructive Haar cover](exact_haar_power_cover_constructive_digit_decoder_20261210.md) gives both onto and Haar there.

At 2 the other \(e-1\) coefficients are odd. Since \(e\) is odd, a single unit input attains residue 1 and two unit inputs attain residue 0; in both cases a unit derivative lifts by Hensel. This also permits the \(2^{eR}\) factor to be nonunit without affecting the local conclusion.

At an odd prime \(\ell\ne p\), all coefficients are units and the factor \(2^{eR}\) is again removable. Let \(H=(\mathbb F_\ell^\times)^e\) and \(g=[\mathbb F_\ell^\times:H]\le e\). Each slot image has size \(1+(\ell-1)/g\). By Cauchy–Davenport the \(e\) slots cover all field residues; any nonzero output has a nonzero input and hence a unit derivative. To get a **nonzero tuple for zero**, first check whether any two of the \(e\) coefficient cosets \(p^jH\) agree. If they do, use those two slots with opposite nonzero values; \(-1\in H\) since \(e\) is odd.

Otherwise \(g=e\) and the coefficient list is the entire coset group. Let \(h=(\ell-1)/e=|H|\). Find \(b\) so that the nonzero values \(1,b,-1-b\) belong to three distinct cosets. Exclude \(b\in H\), \(1+b\in H\), and \((1+b)/b\in H\). The first two exclusions have at most \(h\) values each, and the third has \(h-1\), since \(1+1/b\) cannot be 1. Together they already exclude \(b=0,-1\), and they use at most \(3h-1<eh+1=\ell\) choices. The remaining \(b\) gives the required three different slots, summing to zero with unit derivatives. Thus every residue lifts at \(\ell\) too. CRT combines input residues for the whole modulus.

## The independent positive-region budget

The volume \(V_R\) of \(\{x\ge0:F_R(x)\le1\}\) follows by \(t_i=c_ix_i^e\) for coefficients \(c_i\). The Dirichlet simplex integral gives \(\Gamma(1+1/e)^e/\prod_i c_i^{1/e}\), because the total exponent is one. Here the product in the denominator is \(2^R p^{(e-1)/2}\). The positive integer representation count is at most the lattice-point count of the corresponding dilate by \(X^{1/e}\), giving at most \(V_RX+O_{e,R}(X^{1-1/e})\).

For a residue class mod \(m=p^k\), exactly \(m^{e-1}\) input residue classes feed it by Haar preservation and polynomial congruence. In each input class separately, an \(m\)-mesh cubical comparison against the scaled bounded positive region gives at most \(V_R X/m^e+O_{e,R}((X^{1/e}/m)^{e-1}+1)\) points, uniformly in the translate. The bound follows, for example, by surrounding each counted point with its mesh cube; this enlarges the scaled region by only \(O(m/X^{1/e})\) in volume, since its coordinate faces and its level surface are Lipschitz. Multiplying by the number of feeding classes gives \(V_R X/m+O_{e,R}(X^{1-1/e}+m^{e-1})\). Both errors are \(o(X/m)\) for \(m=o(X^{1/e})\).

This isolates a structural local-to-global obstruction at every odd prime-power degree. The exact Haar decoder and the regular zero constructions are fully local; none can supply the lost positive-region volume.
