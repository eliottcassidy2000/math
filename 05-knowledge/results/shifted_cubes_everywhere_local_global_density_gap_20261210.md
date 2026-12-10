# Exact Haar locally, at least 76% missing globally

December 10, 2026. The [shifted ternary cube cover](https://app.slack.com/archives/C0CR5PHT4LR/p1796889008146639) and its [sparse constructive inverse](shifted_power_haar_exact_sparse_digit_constructor_20261210.md) give an unusually strong local example. Nonetheless the nonnegative integral problem misses most targets, uniformly in every fixed 3-adic chart and even in a range of growing charts. The missing input is archimedean packing, not another local congruence.

Consider \(F(x,y,z)=x^3+3y^3+9z^3\). Then:

- Every integer target passes every congruence modulus: \(F(\mathbb Z_p^3)=\mathbb Z_p\) at every prime.
- For nonnegative integral \(x,y,z\), the upper density of attained values in \([1,X]\) is at most
\[
c=\frac{\Gamma(4/3)^3}{3}=0.2373576475\ldots.
\]
- Uniformly for \(M\) a power of three and any \(r\bmod M\), the number of attained values \(\le X\) in that class is bounded by
\[
\frac{cX}{M}+O(X^{2/3}+M^2).
\]
Thus for \(M=o(X^{1/3})\), at least \(1-c-o(1)=0.7626423524\ldots-o(1)\) of the positive targets in **each** such class are absent. In particular narrowing to any fixed number of 3-adic digits cannot avoid the global gaps.

## All local congruences really pass

The \(p=3\) statement is the exact Haar cover (or use the constructive inverse above). At \(p\ne3\), the three coefficient-weighted cube sets in \(\mathbb F_p\) each have size \(1+(p-1)/\gcd(3,p-1)\). Cauchy–Davenport gives full triple sumset, since \(3(1+(p-1)/3)-2=p\). Every nonzero target therefore has a solution with a nonzero coordinate and hence a nonzero partial derivative. For target zero, the projective diagonal cubic \(F=0\) is smooth (the coefficients and three are units), so the [genus-one Hasse bound](https://www.math.ens.psl.eu/~odegaay/EdixhovenAGnotes.pdf#page=105) yields a nontrivial rational point even at \(p=2\). Its affine vector again has a nonzero partial derivative. Hensel lifts the field solutions to any specified \(p\)-adic target in the corresponding residue class. CRT combines their reductions for each finite modulus.

## Volume and the whole bank of ternary charts

Let \(R=X^{1/3}\) and \(\mathcal B_R=\{x,y,z\ge0:F(x,y,z)\le R^3\}\). Its volume is \(cR^3\): substitute \(x^3/R^3,\ 3y^3/R^3,\ 9z^3/R^3\) and integrate over the simplex. For any residue triple \(\mathbf b\bmod M\), represented by a vector in \([0,M)^3\), its grid points inside \(\mathcal B_R\) have count
\[
\frac{cR^3}{M^3}+O(R^2/M^2+1),
\]
uniformly in \(\mathbf b\). To see this, put a cube of side \(M\) at each such grid point as its lower corner. The union is contained in a weighted \(\ell^3\)-ball of radius \(R+M(1+3+9)^{1/3}\) in the positive orthant. Conversely it contains all of \(\mathcal B_R\) above the three coordinate cuts \(x_i\ge b_i\), because rounding down each coordinate cannot increase \(F\). The volume between those bounds is \(O(R^2M+M^3)\); divide by \(M^3\).

Exact 3-adic Haar means that for each \(r\bmod M\) there are precisely \(M^2\) residue triples of inputs giving \(r\): the \(M^3\) input triples are equally likely and the \(M\) outputs are equally likely. Sum the grid estimate over those triples to obtain the claimed bound. Counting distinct values rather than triples only decreases the count. The sparsity of the \(p\)-adic inverse gives no replacement for this global volume: with at most two nonzero nonnegative integer variables the analogous count is only \(O(X^{2/3})\).

This deliberately separates local completeness (even exact Haar) from the sign and height constraints of sums in the integers. In a Pollock-style argument it is the global counting or packing step, not a bigger local atlas, that must bridge this gap.
