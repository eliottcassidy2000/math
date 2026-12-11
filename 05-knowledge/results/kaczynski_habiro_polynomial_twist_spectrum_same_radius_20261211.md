# At one Habiro radius slope, a whole polynomial of Frobenius twists

This extends [Gauss's equal-radius degree-p pair](./gauss_habiro_equal_radii_wild_frobenius_pullback_20261211.md) in Fermat's relative-Frobenius Robba model. The ordinary annulus and all of the specified Habiro valuation tests are held fixed. Varying a separable polynomial covering realizes the zero set of any monic polynomial of prescribed degree and nonzero constant as the line-loss spectrum. This is a result in that model, not a construction of Scholze's solid chart or absolute shtuka.

Write \(Z=S^{-1}\). Take \(T^{-1}=P(Z)\) with \(P\in\mathbb F_p[Z]\) monic of degree \(N\) divisible by \(p\), with zero constant, and let \(d\) be its largest exponent not divisible by \(p\) with nonzero coefficient \(a_d\). Assume such an exponent exists. The map commutes with relative Frobenius. At every radius \(x=v(S)>0\), \(v(T)=Nx\) by strict dominance of its highest pole. On this annulus the covering is finite étale: for any inverse parameter of negative valuation the Newton polygon puts all \(N\) roots at the specified radius, and \(P'(Z)\) has a unique dominant nonzero term (the contribution from \(d\)) there. Thus every forward and inverse Habiro Gauss test depends only on \(N\), exactly as in Gauss's computation.

On the negative ray part of \(Q_\lambda=\operatorname{coker}(\Phi-\lambda)\), retain basis addresses \(E_m=[T^{-m}]\), \(p\nmid m\). For \(m>1\) prime to \(p\), the largest exponent of \(P(Z)^m\) not divisible by \(p\) is
\[
 e_m=N(m-1)+d,\qquad [Z^{e_m}]P(Z)^m=m a_d.
\]
Indeed an exponent not divisible by \(p\) must include an exponent from a factor not divisible by \(p\). One such choice at its maximum \(d\), and all other choices \(N\), uniquely attains the claimed maximum (with \(m\) choices of that factor). Poles divisible by \(p\) reduce to at most \(Nm/p\), strictly below \(e_m\) for \(m\ge2\). After Frobenius-ray reduction the top pivot is still \(e_m\) with unit coefficient. In contrast the first column is supported in addresses at most \(N\), and no higher pivot is that small.

These strictly increasing unit pivots prove the kernel is zero unless the reduced first column vanishes, in which case the kernel is exactly \(K E_1\). For overconvergent inputs take the largest \(m>1\) among those with minimum coefficient valuation; its pivot survives modulo the next valuation. Existence follows from linear growth of coefficient valuations, and all column coefficients have nonnegative valuation since \(\lambda\) is a unit. This separates the negative part; the constant summand at \(\lambda=1\) is carried identically. The missing pole channels have ordinary density \((1-1/p)(1-1/N)\); removing any possible finite first-column pivot does not alter the density. As in the degree-p case, descending elimination of finite truncations passes to overconvergent series because the pivots are units, grow linearly and move exponents only downward.

In particular take \(N=p^r\) and \(P(Z)=\sum_{j=0}^r a_j Z^{p^j}\), \(a_0\ne0,a_r=1\). Then the first column is exactly
\[
 \left(\sum_{j=0}^r a_j\lambda^j\right) E_1.
\]
So **any** monic polynomial of degree \(r\) over \(\mathbb F_p\) with nonzero constant can be the twist-loss polynomial at the same slope \(p^r\). Over \(\mathbb F_p((u))\) its unit roots lie in \(\mathbb F_p^\times\); after extending the constants its other roots can be read too. Multiplicities can be kept by treating the twist as a parameter rather than evaluating it. On the marked line the exact comparison over \(\mathbb F_p[\lambda,\lambda^{-1}]\) is multiplication by this polynomial, with the full ideal (including multiplicities) not visible to the radius ledger.
