# The Hodge fiber lattice is the leading K-theory lattice on surface Brauer–Severi products

Let \(S\) be any smooth connected projective complex surface, \(K=\mathbb C(S)\), and \(X\to S\) a labeled product of smooth Severi–Brauer schemes. Write \(Y=X_K\) for the generic fiber, and let \(\alpha_i\) and \(n_i\) be the Brauer classes and degrees. The [integral Brauer derivative criterion](https://github.com/eliottcassidy2000/math/commit/ba142cad6709f3f2574278489b8933315af79b98) identifies the Hodge fiber lattice in codimension \(d\) and proves that all integral Hodge classes of zero fiber term are algebraic, including torsion.

**Result.** This Hodge fiber lattice equals the degree-\(d\) leading lattice of the image of algebraic \(K_0(Y)\) in split \(K_0\) (where the filtration is imposed on the *split* ring). In particular in codimension \(d\ge1\) the integral Hodge defect is killed by
\[
 \boxed{(d-1)! .}
\]
It is also killed by the [sharp uniform torsion-filtration bound](https://github.com/eliottcassidy2000/math/commit/abd689d3edbf38c7da4d7d984f480de5e016c4ca), so for a prescribed span one can take the gcd of the two bounds. There is **no integral Hodge defect in codimensions one, two or three**, over any such surface and for any number of factors, periods or torsion in the base. A potential \(p\)-primary defect can first occur in codimension \(p+1\), and for \(p=2\) not before codimension four. These claims concern this class of products, not the general Hodge conjecture.

## 1. The full K-theory image is a multiplicative-derivative kernel

On the split fiber put \(z_i=[\mathcal O(-1)_i]\), \(t_i=1-z_i\), and
\[
 R=\mathbb Z[t_i]/(t_i^{n_i}),\qquad I=(t_1,\ldots,t_m).
\]
Define a derivation from \(R\) to \(\operatorname{Br}(K)\otimes R\) by \(\mathfrak D(z_i)=\alpha_i z_i\). It is well-defined because \(n_i\alpha_i=0\) kills the derivative of \(t_i^{n_i}\). The products \(z^{\mathbf a}\) for \(0\le a_i<n_i\) are an integral basis, and \(\mathfrak D\) is diagonal in it, acting by \(\sum_i a_i\alpha_i\). In this notation the [Peyre–Panin restriction theorem](https://sites.ualberta.ca/~karpenko/publ/hbl.pdf#page=36) says the split \(K_0\) image is the lattice on basis vectors \(\operatorname{ind}(\sum_i a_i\alpha_i)z^{\mathbf a}\) (changing all Brauer signs makes no difference). By [surface period equals index](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/37FEECA08722B5BF91AA247D95E71B6E/S0010437X07003144a.pdf/div-class-title-twisted-sheaves-and-the-period-index-problem-div.pdf), this is exactly \(\ker\mathfrak D\).

The derivative lowers the \(I\)-adic order by at most one. For an element in \(I^d\) with leading term \(F(t)\), its degree-\(d-1\) derivative is \(-\sum_i\alpha_i\partial_{t_i}F\): the extra \(t_i\) in \(\mathfrak D(t_i)=-\alpha_i(1-t_i)\) only reaches the next degree. This is the integral Hodge test on the fiber. Thus the leading \(K\)-lattice is contained in the leading Hodge lattice.

## 2. Binomial divisibility lifts every Hodge monomial to \(K_0\)

For the converse work \(p\)-locally. Choose an integral Smith basis \(\ell_i\) of the multidegree lattice for its map to the finite Brauer span; denote the independent \(p\)-primary images by \(\lambda_{i,p}\) and their orders by \(p^{a_i}\). As in the derivative criterion, express the canonical fiber polynomial \(F\) in that basis **in the ordinary polynomial ring**, imposing the original fiber truncations only at the end. The derivative condition is unchanged because none of the original derivatives were truncated. A term on \(\prod_i\ell_i^{k_i}\) must have coefficient divisible by \(p^j\), where \(j=\max_{k_i>0}(a_i-v_p(k_i),0)\).

Let \(z_{\ell_i}\) be the product of the \(z_\nu\) with integer exponents of \(\ell_i\), allowing negative exponents since each \(z_\nu\) is a unit. Consider
\[
 Z_{\mathbf k}=p^j\prod_i(1-z_{\ell_i})^{k_i}.
\]
To see it is in the \(p\)-localized \(K_0\) image, expand by the binomial theorem. A summand labeled by \(0\le h_i\le k_i\) is a multiple of \(z_{\sum_i h_i\ell_i}\) with coefficient \(p^j\prod_i(-1)^{h_i}\binom{k_i}{h_i}\). For \(h_i>0\),
\[
 v_p\binom{k_i}{h_i}\ge v_p(k_i)-v_p(h_i)
\]
by \(\binom{k_i}{h_i}=(k_i/h_i)\binom{k_i-1}{h_i-1}\). Thus the coefficient valuation is at least \(a_i-v_p(h_i)\) for every such \(i\), and hence at least the valuation of the period of \(\sum_i h_i\lambda_i\). This also gives a direct algebraic realization of each summand, even for Laurent exponents outside the basis window: an opposite twisted vector space of rank equal to the index cancels the obstruction of the geometric line bundle of multidegree \(\sum h_i\ell_i\), giving a genuine vector bundle of this rank times the geometric line class after splitting. Its rank has the required valuation by period–index. Prime-to-\(p\) factors are units here.

Each \(1-z_{\ell_i}\) has first term \(\ell_i(t)\). So \(Z_{\mathbf k}\in I^d\) has precisely the required leading monomial with coefficient \(p^j\). Summing the constructions lifts \(F\) in split \(K\)-theory at each prime. Equality of the two integral lattices follows by localization; they are sublattices of the finite free fiber lattice. The binomial argument is where this low-degree statement saves a simultaneous splitting degree: it pays for each line character separately, only after its coefficient is known.

## 3. Chern classes, the factorial, and degree three

Let \(Z\) be a \(K_0(Y)\) lift of the leading element (or first work locally and clear a denominator prime to the prime in question). On the split product, \(\operatorname{ch}(t_i)=1-e^{-x_i}\), so \(\operatorname{ch}_{<d}(Z)=0\) and \(\operatorname{ch}_d(Z)=F(x)\). The Chern/Newton identity then gives
\[
 c_d(Z)|_{Y_{\bar K}}=(-1)^{d-1}(d-1)!\,F(x).
\]
This rational calculation is integral on the split Chow group because that group is torsion-free. The Chern class is defined on virtual bundles; the formula makes it legitimate to clear a localization denominator first. Importantly, we have not assumed that \(Z\) lies in degree \(d\) of the *unsplit* coniveau filtration, which can differ from its pullback from the split ring. See the related factorial in [Riemann–Roch without denominators](https://grothendiecksga.com/read/sga6/en/XIV-3.html).

Close the resulting generic cycles in \(X\) to lift the multiplied fiber class. The lower layers are algebraic by the unrestricted-surface Hodge test, so the factorial kills the full defect. In particular if \(p\ge d\), the leading \(K\)-lattice is exactly the algebraic Chow image \(p\)-locally. In degrees one and two this gives the integral conclusion directly. For degree three the only remaining prime is 2. Every degree-three Smith monomial has at most three distinct variable factors; hence its scaled 2-primary subgroup has at most three generators. The [triple-linkage and monomial transfer argument](https://github.com/eliottcassidy2000/math/commit/abd689d3edbf38c7da4d7d984f480de5e016c4ca) splits that scaled subgroup of exponent \(2^j\) by degree \(2^j\): at each step link the at most three order-two truncations over the current complex surface function field. Transfer of the monomial then costs just the coefficient \(2^j\) already present, with no extra factor of 2. This proves the codimension-three conclusion and, for example, all degrees when total relative dimension is at most three.

The [exponent-\(p\) graded Hodge count](https://github.com/eliottcassidy2000/math/commit/71720169222647acd7946b26374768c33f760687) motivated distinguishing an allowed leading lattice from the actual defect. The seminar's [short syndrome labels](https://app.slack.com/archives/C0CR5PHT4LR/p1796932175789549) suggested testing the derivative in a basis which diagonalizes the readout; the [older surface monomial transfer](https://github.com/eliottcassidy2000/math/commit/abd689d3edbf38c7da4d7d984f480de5e016c4ca) supplies the separate codimension-three improvement. The proved equality is with the leading split \(K\)-lattice, not with the Chow image in all degrees, and makes no claim about the general rational Hodge conjecture.
