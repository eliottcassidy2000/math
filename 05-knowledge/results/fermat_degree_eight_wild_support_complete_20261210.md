# The remaining four-offset wild pairing counts in degree eight

**Complete census.** This settles the four orbits left by the [208-support classification](fermat_degree_eight_wild_support_partial_20261210.md), hence gives the invertible-map count for every support \(S\subset\mathbb Z/8\). Work over \(Q=q^8\), with \(q\) any prime power, and denote the four-term generator-progression count by \(C_4=C_4(q,8)\) as in the preceding note. Let
\[
 t=q^4,\qquad E=\frac{q^4-1}{q-1},\qquad
 g=\begin{cases}1&q\ \text{even},\\2&q\ \text{odd}.\end{cases}
\]
The new counts \(I(S)\), up to translation and reflection, are
\[
 \begin{array}{c|l}
 S & (I(S)-C_4)/(q^6(Q-1))\\ \hline
 \{0,1,2,4\},\ \{0,1,3,5\}&
      {4\brack2}_{q^2}+(q+1-g)(t+1)E\\
 \{0,1,3,4\},\ \{0,1,2,5\}&
      (t+1)(1+q^2 E).
 \end{array}
\]
For \(q=2\) these counts are \(1{,}247{,}631{,}360\) and \(1{,}250{,}405{,}760\) respectively, versus \(C_4=1{,}233{,}481{,}920\). This is a census of marked support spaces and the corresponding nondegenerate pairings, not fields or lifting counts.

## 1. An eight-step skew closure

Use a generator \(\sigma\) of \(\operatorname{Gal}(\mathbf F_Q/\mathbf F_q)\), writing \(Z\) for its skew indeterminate: \(Z a=\sigma(a)Z\). A monic skew polynomial \(F\) of degree four has a four-dimensional kernel exactly when
\[
                          Z^8-1=G F
\]
for a monic degree-four \(G\). Right division gives a remainder of degree less than four that vanishes on the kernel, hence zero by the generalized Moore root bound. Conversely the skew identity makes \(\operatorname{im}F\subseteq\ker G\); the same root bound forces equality of the dimensions at four. In particular the constant \(c\) of \(F\) is nonzero. Write \(\bar x=\sigma^4(x)\) and \(k=\mathbf F_{q^4}\).

## 2. The consecutive-prefix case

Take \(F=Z^4+aZ^2+bZ+c\). When \(b=0\), every two-dimensional subspace over \(\mathbf F_{q^2}\) has one monic annihilator of this form (Moore interpolation in \(\sigma^2\)). This contributes \({4\brack2}_{q^2}\).

For \(b\ne0\), coefficient comparison first forces
\[
 G=Z^4-\bar a Z^2-\bar b Z+\ell,\qquad
 \ell=a^{\sigma^2}\bar a-\bar c=-1/c .
\]
The remaining coefficients require
\[
 \bar b/b=-c^{-1-\sigma},\quad
 \bar a b^{\sigma^2}=-\bar b a^\sigma,\quad
 \bar a c^{\sigma^2+1}+\bar b b^\sigma c+a=0.
\]
The last condition excludes \(a=0\). From the first and its conjugate, \(C=c\bar c\) lies in \(\mu_{q+1}\subset \mathbf F_{q^2}\). Also \(C\ne1\), since \(a^{\sigma^2}\bar a c=C-1\). Replacing the input by a scalar multiple and restoring monicity multiplies \(c\) by a norm-one element. For each \(C\) we may therefore fix \(c\in\mathbf F_{q^2}\) with \(c^2=C\): such a square root exists, since \(q-1\) is even in odd characteristic and squaring is surjective in characteristic two. Write \(\eta=c^{1+\sigma}=\pm1\) and \(\kappa=-\eta\), interpreting the signs in the field.

Now \(\bar b=\kappa b\). Set \(a=b^{1+\sigma}v\). The middle condition becomes \(\bar v=\eta v^\sigma\), and since \(\sigma^8=1\) this gives \(v^\sigma=\eta v\) and \(v^{\sigma^2}=v\) (iterate \(\sigma^3(v)=\eta v\) three times). The last condition becomes
\[
 (C+1)v=\eta c .
\]
This excludes \(C=-1\) and fixes a \(v\) satisfying the required Frobenius relation. The remaining equality \(a^{\sigma^2}\bar a c=C-1\) is
\[
       b^{1+\sigma+\sigma^2+\sigma^3}=(C-1)/(v^2 c).
\]
The right side has \(\sigma\)-ratio \(\kappa\): using \(c^\sigma=\eta/c\), it is \((C-1)(C+1)^2/c^3\). As \(b\) ranges over the nonzero \(\kappa\)-eigenline of the bar involution, its fourfold product ranges over this entire nonzero \(\kappa\)-eigenline for \(\sigma\), with fibers of size \(E\). To see this, the \(\sigma\)-ratio of the product is \(\bar b/b=\kappa\), and scaling \(b\) by \(k^*\) multiplies it by the surjective norm \(k^*\to\mathbf F_q^*\). There are \(q+1-g\) admissible \(C\)'s, and each has \(t+1\) choices of the original \(c\). This proves the first monic count. It applies also with generator step three, which carries the consecutive-prefix support to the \(0135\) orbit up to translation/reflection. All norm and Frobenius calculations remain valid for any generator.

## 3. The split case via a norm-one parameter

Let \(F=Z^4+a Z^3+bZ+c\), now with the standard \(q\)-Frobenius. Write \(A_i=\sigma^i(a)\), and likewise for other indexed quantities. The coefficients of \(G=Z^4+dZ^3+eZ^2+fZ+h\) at the top force
\[
    d=-A_4,\qquad e=A_4A_3,\qquad f=-b^{\sigma^4}-A_4A_3A_2 .
\]
The bottom forces \(h=-1/c\) and \(f=b/c^{1+\sigma}\). If either \(a\) or \(b\) is zero, the other is zero by the degree-one and degree-two identities. Then \(\bar c c=1\) contributes \(t+1\) monic maps.

Otherwise set \(u=A_3 c^\sigma/b\) and \(U_i=\sigma^i(u)\), with all subscripts cyclic modulo eight. The degree-two and lower equations give
\[
 c=-\frac1{U_0U_1},\qquad b=-\frac{A_3}{U_0U_1U_2},\qquad
 f=-A_3U_1,\qquad h=U_0U_1.
\]
With these substitutions the degree-three comparison and the top formula for \(f\) give, respectively,
\[
 A_3A_5=U_2+(U_0U_1U_2U_3U_4)A_0/A_4,\qquad
 A_2A_4=U_1+\frac{A_7}{U_4U_5U_6A_3}.
\]
Shifting the first identity by \(\sigma^{-1}\) and comparing forces \(\prod_iU_i=1\). With this imposed, the degree-four comparison is equivalent to
\[
                       A_1A_3=U_0+U_2 A_1/A_5.
\]
For example degree four reads
\(U_0U_1=1/(U_4U_5)-A_4A_6/(U_3U_4U_5)+A_3A_1U_1\); use the degree-three identity shifted by \(\sigma\). Comparing the degree-four equation to the degree-three equation shifted by \(\sigma^{-2}\) also gives
\[
                 (A_1/A_5)(A_2/A_6)=U_6U_7U_0U_1.             \tag{*}
\]

**Orbit reduction.** Under input scaling by \(w\) and restoring monicity, \(u\) is multiplied by \(w^{\sigma^4+\sigma^6-\sigma^5-\sigma^7}\). Since \(\operatorname{Nm}_{Q/q}u=1\), write \(u=v^\sigma/v\); then scaling permits multiplying \(v\) by an arbitrary \((q^2+1)\)-st power. Every such coset contains a \(v\) in \(k\), or, in odd characteristic, a \(v\) with \(\bar v=-v\). In cyclic exponent coordinates modulo \(q^2+1\), elements of \(k^*\) generate the step \(t+1\equiv2\); in odd characteristic the anti-invariant line gives the additional odd exponent \((t+1)/2\). Thus each orbit meets \(u\in k\) with \(\operatorname{Nm}_{k/q}u=s=\pm1\). In the norm-one group of size \((Q-1)/(q-1)\), every scaling orbit contains the same proportion of this subgroup of size \(gE\) (intersection with the scaling subgroup has fixed size). So after counting over \(u\) in this subgroup, multiply by \((t+1)/g\) to recover the total.

**Normalized solutions.** For \(u\in k\), put \(R=A_1/A_5\). Equation (*) reads \(R^{1+\sigma}=s\) and \(\bar R R=1\). It follows that \(R^{\sigma^2}=R\), hence \(\bar R=R\), \(R^2=1\), and \(s=1\). Thus \(a\) belongs to the \(R\)-eigenline of bar. The remaining condition is simply
\[
                     a^\sigma a^{\sigma^3}=u+R u^{\sigma^2}.
\]
Conversely this condition, \(\bar a=Ra\), and \(u\in k\) of norm one imply the degree-three and degree-four identities above and all the others, with \(b,c,f,h\) given by substitution. The target belongs to the \(R\)-eigenline of \(\sigma^2\) on \(k\). Each nonzero target there has \(q^2+1\) preimages for \(a\) in the chosen bar eigenline, by scaling \(a\) by \(k^*\) and taking its norm to \(\mathbf F_{q^2}\), followed by \(\sigma\).

There are \(E\) norm-one \(u\)'s in \(k\). For even \(q\) the sole \(R\) is one, and \(q+1\) of these give zero target, precisely the norm-one elements of \(\mathbf F_{q^2}\). For odd \(q\), \(R=-1\) has \(2(q+1)\) zero targets, the two norm fibers of \(\mathbf F_{q^2}/\mathbf F_q\) over \(\pm1\). For \(R=1\) in odd characteristic there are none: \(u^{\sigma^2}=-u\) would make \((u^{q+1})^2=\operatorname{Nm}_{k/q}u\) a nonsquare in \(\mathbf F_q\), since \((u^{q+1})^{q-1}=-1\). So in both cases the number in the normalized subgroup is \(g(E-q-1)(q^2+1)\). Multiply by \((t+1)/g\) and add the binomials to obtain \((t+1)(1+q^2 E)\).

## 4. From the monic counts to the orbit census

For the consecutive-prefix support the first three columns have Moore ranks \(\min(j,3)\) on a \(j\)-dimensional subspace. The split support \(0134\) also has these ranks. In fact on a three-space the \(0,1\) columns are independent; if all four columns had rank only two, monic annihilators \(P=Z^3+aZ+b\) and \(Q'=Z^4+cZ+d\) would both exist. Right division would force \(Q'=(Z+\ell)P\). Its \(Z^2\) coefficient implies \(a=0\), impossible since a cubic binomial over degree eight has kernel dimension at most \(\gcd(3,8)=1\). This proves equality of the first four kernel-incidence moments with the four-term progression (\(j=0,1,2,3\)). Nonzero kernel sizes above four cannot occur in either case, and the zero map is unchanged. Consequently the invertible count increases by \(q^6\) times the extra number of dimension-four kernels, by subspace Möbius inversion. The latter count is \((Q-1)\) times our monic counts.

For the complementary orbit \(0125\) apply the [Fourier dual formula](fermat_wild_cutoff_rank_fourier_dual_20261210.md#1-fourier-duality-reads-the-missing-support) to \(0134\). The first four moments again cancel, leaving \(q^{28}Q^{-4}q^{10}=q^6\) times the rank-four correction, since the \(j=4\) Gaussian product coefficient is \(q^{10}\). Its count therefore agrees with the split support's. This finishes the two dual pairs and all eight size-four orbits.

The [exact replay](../../04-computation/experiments/fermat_degree_eight_wild_support_complete_20261210.js) performs skew division over \(\mathbf F_{256}\), obtaining respectively \(867,867,1037\) monic kernels for the two prefix generators and the split shape. It finds \(510,510,1020\) genuinely mixed monic kernels within those. The preceding [degree-seven completion](fermat_degree_seven_wild_support_census_20261210.md) supplies the coefficient-comparison route; the [degree-eight semilinear square](fermat_degree_eight_wild_support_partial_20261210.md) suggests changing the fixed field, while the [Pollock parity quotient](pollock_sitewise_twist_mask_quotient_20261210.md) suggests taking the scaling quotient before counting the residual phases.
