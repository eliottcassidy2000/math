# An ordered jet-lattice estimate and its boundary obstruction

2026-12-09. This is an exact genus-zero global-section calculation after the [four-point cotangent and Fermat tests](absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md) and [Kummer common-frame test](absolute_shtuka_kummer_torsor_overlap_20261209.md). It uses actual ordered transports, calculates how much determinant is spent on each grade, and produces a section with nonzero evaluation. It also proves why the *total* determinant cannot give an adequate small-section estimate. This is not the missing abc/Vojta theorem or a construction internal to Gestalten. [Bost–Chambert-Loir](https://arxiv.org/abs/math/0702593) provide the broader arithmetic slope framework.

## 1. Transport the entire jet, not its determinant

Write \(V_d=\mathbb Z[X,Y]_d\), \(P=[a:c]\) with primitive \((a,c)\), and \(\ell_P=cX-aY\). At each of finitely many p, choose an integral chart with a marked disc of radius \(p^{-e_p}\), containing P, where \(e_p\ge0\) is integral. Assume the homogeneous vector \((a,c)\) has unit denominator in that chart; this holds automatically for the marked boundary charts of \(a+b=c\) specified below. Use an integral basis of linear coordinates \((u,v)\in\mathrm{GL}_2(\mathbb Z_p)\), with t=u/v centered on the disc and \(v(P)\) a unit. Set
\[
 \nu_{p,e}(f)=\min_i(v_p(f_i)+i e_p),\qquad
 f=\sum_i f_i u^i v^{d-i}.
\]
This is the Gauss valuation after substituting \(t=p^{e_p}z\). It is invariant under a change of coordinates which is an isomorphism of the *marked integral disc* (and a unit change of the local line frame). For arbitrary changes, transport the norm rather than silently declaring the new unit radius. Explicitly if \(t=(\alpha s+\beta)/(\gamma s+\delta)\) in the changed homogeneous basis, the section transport in the trivializations is \((\gamma s+\delta)^d F((\alpha s+\beta)/(\gamma s+\delta))\). Pullbacks compose in order by matrix multiplication. Equal determinants do not imply equal transports: the two orders of upper and lower unit shears have different substituted jets already for \(d=1\).

For prescribed thresholds \(R_p\ge0\), put
\[
 \mathcal L_d=\{f\in V_d:\nu_{p,e}(f)\ge R_p\text{ at each marked }p\}.
\]
Each prime costs exactly \(p^{\sum_{i=0}^d(R_p-i e_p)_+}\) in the coefficient index. Indeed in that integral chart the constraints are diagonal coefficient divisibilities, and the global finite-index lattice has precisely those completions by CRT. In particular the literal product of local indices is valid here **between distinct primes**, not for arbitrary overlaps within one prime.

A same-prime control makes the distinction explicit. For two centers \(u,v\in\mathbb Z_p\) and \(d\ge1\), imposing \(f(u)\equiv0\bmod p^R\), \(f(v)\equiv0\bmod p^S\) has total index
\[
 p^{R+S-\min(R,S,v_p(u-v))}.
\]
In a common chart the image consists of two evaluations whose difference is divisible by \(v-u\), realized by the two degree-one coefficients (when \(u=v\), it is the diagonal). Reduce in the respective target residue rings. The overlap credit is the power of p corresponding to the common residue ring where the two values must agree. Counting both as independent costs overcharges by exactly that amount. This is a toy example of how to pay the index of an ordered comparison rather than the number of tests.

## 2. The flag pays the determinant one quotient at a time

Filter \(\mathcal L_d\) by actual order of vanishing at P:
\[
 F_j=\mathcal L_d\cap \ell_P^j\mathbb Q[X,Y]_{d-j},\quad 0\le j\le d,\qquad F_{d+1}=0.
\]
Every integral element of \(F_j\) is \(\ell_P^j g\) with \(g\) integral by Gauss's lemma and the primitivity of \(\ell_P\). In each chosen chart \(\nu_{p,e}(\ell_P)=e_p\): its constant term is divisible by \(p^{e_p}\) since P is in the disc; when \(e_p>0\) its linear coefficient is a unit since the linear form is primitive. At \(e_p=0\) primitivity directly gives the minimum zero. Multiplicativity of Gauss valuation then reduces the constraints on g to \(R_p-j e_p\) in degree \(d-j\).

Define the integer
\[
 M_j=\prod_p p^{(R_p-j e_p)_+},\qquad H=\sqrt{a^2+c^2}.
\]
The map \(\ell_P^j g\mapsto g(a,c)\) on \(F_j\) has kernel \(F_{j+1}\) and image exactly \(M_j\mathbb Z\). Locally evaluation lies in the claimed ideal since the point is on the disc, and hits its generator times a unit by taking just the allowed constant coefficient in the local chart. At unmarked primes primitivity gives a unit value. Localization of the global image is the local image, since the conditions are on a finite-index lattice; this proves the integral image statement.

Give \(V_d\otimes\mathbb R\) the orthogonally invariant Bombieri coefficient norm: orthogonal unit coordinates \(U,W\) have \(\|U^{d-j}W^j\|^2=\binom dj^{-1}\). Choose \(U=(aX+cY)/H\) and \(W=\ell_P/H\). Then \(F_j/F_{j+1}\) is the projected lattice on the \(j\)th orthogonal line, with generator length
\[
 q_j=\frac{M_j\,H^{2j-d}}{\sqrt{\binom dj}}.
\]
Indeed the coefficient of \(U^{d-j}W^j\) is \(H^{2j-d}g(a,c)\). The product of these lengths gives the exact covolume; the archimedean factors \(H^{2j-d}\) cancel in the product and \(\prod_j\binom dj^{-1/2}\) is the original coefficient-lattice covolume. But the ordered factors do **not** cancel for nonvanishing on an individual quotient.

There is also a literal Pythagorean determinant in the *ordinary* Euclidean coefficient metric. Multiplication by \(\ell_P\) has bidiagonal matrix, whose Gram determinant is
\[
 \det(\mathrm{mult}_{\ell_P}^{\,t}\mathrm{mult}_{\ell_P})
 =\sum_{j=0}^d a^{2j} c^{2(d-j)}
\]
by Cauchy–Binet (the maximal minors are the monomials \(a^j c^{d-j}\) up to signs). Thus the actual covolume of the kernel of evaluation inside \(\mathcal L_d\) is \([\mathbb Z^{d+1}:\mathcal L_d]\,\sqrt{\sum_j a^{2j}c^{2(d-j)}}/M_0\) in that metric. At degree one the Pythagorean norm is exactly \(\sqrt{a^2+c^2}\); this is an area/evaluation law, not an assertion that the aliquot numbers themselves are legs and hypotenuse.

## 3. Constructive small section, and a sharp reason not to average the grades

For every j there is an integral \(f_j=\ell_P^j g_j\in F_j\) with \(g_j(P)=M_j\) and
\[
 q_j\ \le\ \|f_j\|_{\mathrm B}\
 \le\left(q_j^2+\frac14\sum_{k>j}q_k^2\right)^{1/2}.
\]
Choose an integral generator of each projected quotient, then reduce the deeper orthogonal coordinates of the desired lift by successive nearest-integer subtraction of those generators. Clear in increasing k: a lift from \(F_k\) has no earlier component, so already-cleared coordinates and the desired evaluation remain unchanged. The retained coordinate is exactly \(q_j\), and every later coordinate ends in a half-interval of length \(q_k\) on either side. This is an explicit global nonvanishing section estimate at j=0. It pays all local determinants but correctly retains the *tail* of the ordered budget. More generally the same estimate is a lattice statement for any full integral flag with those projected lengths; its arithmetic content here is the exact formula for the lengths.

**A determinant-only obstruction on the actual marked boundary.** Let \(a=k,b=k+1,c=2k+1\). These are pairwise coprime, \(a+b=c\), and put \(M=abc\). For p meeting one of 0,1,∞ use its actual depth \(e_p=v_p(abc)\) and set \(R_p=d e_p\). The chart at infinity is taken with denominator X, so the primitive evaluation has unit denominator there. For fixed d the determinant radius in the Bombieri norm is \(\asymp_d M^{d/2}\asymp_d c^{3d/2}\), since \(\sum_{j=0}^d(d-j)=d(d+1)/2\). But every section nonzero at P has norm at least \(q_0=M^d/H^d\asymp_d c^{2d}\). The section \((bc\,X)^d\) is allowed and has that same order of norm: at each boundary \(bcX\) has Gauss value at least e, as follows by checking 0,1,∞. So the separation is a true power of c, not a loose inequality or a failure to find a better basis. The determinant-scale sections furnished by Minkowski cannot do the needed nonvanishing. In this family the degree-d lattice is even the symmetric power of the degree-one lattice: locally use the basis \((u,p^{e_p}v)\) and compare its homogeneous monomials; integral lattices with the same completions are equal.

**The literal 20–41–42 instance.** Set k=20, so \(a=20,\ b=21=\sigma(20)/2,\ c=41,\ M=17220\). In degree one the coefficient pair of a section is \((41r,20s)\) with \(r+s\equiv0\bmod21\), by reading the boundaries at infinity, zero, and one in that order. The first nonzero evaluation level is \(r+s=\pm21\). For +21, minimizing \(41^2r^2+20^2(21-r)^2\) over integers gives \(r=4,s=17\), i.e. \(f=164X+340Y\). Higher absolute evaluation levels cannot improve its norm, since the archimedean lower bound is at least \(2M/H\), larger than this candidate norm. Its norm is \(\sqrt{142496}\approx377.49\), versus a determinant radius \(\sqrt{17220}\approx131.2\). The vanishing direction \(41X-20Y\) has norm \(\sqrt{2081}\approx45.62\). These are three different budgets on the same marked rational point, not numerical analogies.

## 4. The divisor comparison really is unique on the balanced rail

On the [double-null divisor rail](aliquot_220_820_double_null_log_zeta_20261209.md) \(N=p^2qr\) for distinct primes, the squarefree read gives \(F=10,U=3,S=7\), thus \(F=U+S\). Keep \(m=p^2q\) as the marked core. If the missing prime r has binary order 20 and \(\sigma(mr)=\sigma(m)^2\), then r=41 by [the period-20 factorization](aliquot_period20_mathieu_hexads_signed_mod19_20261209.md), and coprime multiplicativity forces \(\sigma(m)=r+1=42\). Hence \((p^2+p+1)(q+1)=42\). The only odd divisors of 42 are 1,3,7,21; the only one of the stated quadratic form for prime p is 7, at p=2. Thus q=5, m=20 and \(N=820\). Conversely 820 works, and \(\sigma(820)=42^2=1764\). This extends uniqueness beyond first fixing a 4q core. The two readings select the same marked object but remain independent: the divisor shape alone does not select r, and agreement of the two scalar transfers is not agreement of all jets.

## Next quantitative gate

The flag construction works without a hypothetical global shtuka. What is still needed is a **mixed-prime transverse estimate**: a richer marked choice of sections or overlap maps for which the evaluation quotient does not sit at an unaffordable successive height, while the actual boundary data remain that of \(x,1-x,\infty\). The counterexample proves that changing constants in a total-determinant Siegel/Minkowski argument cannot fix this on the same one-point depth lattices. The natural next tests are a genuine multi-point interpolation inequality or a slope estimate in the positive-genus Fermat model, with nonvanishing enforced instead of inferred from the determinant.
