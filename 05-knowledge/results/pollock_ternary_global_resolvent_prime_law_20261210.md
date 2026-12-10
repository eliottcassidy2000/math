# Global two-cubic readout for ternary Pollock densities

Fix $n\ge1$, and write
$$
f_n(X)=X^3-X-6n,\qquad h_n(Y)=Y^3-12Y+972n^2-20.
$$
At every good prime $p$ (exclude $2,3$ and the primes dividing $(1-243n^2)(1-27n^2)$), let $r_p,s_p$ be the numbers of roots of $f_n,h_n$ in $\mathbb F_p$, and $\epsilon_p=\left(\frac{1-243n^2}{p}\right)$. If $a_p$ is the trace of the fixed Fermat elliptic cubic, then the exact ternary density is
$$
\delta_p(n)=1+\frac{2(r_p-1)+\epsilon_p(s_p-1)}p+\frac{a_p}{p^2}.
$$
This includes primes where $f_n$ has **no** root, which the earlier [single-conic readout](https://github.com/eliottcassidy2000/math/blob/b4c3802eaf434a148d781c019295702d7aac1f4b/05-knowledge/results/pollock_ternary_cubic_surface_picard_pole_20261210.md) did not handle explicitly. An exact Chebotarev law follows for the numerator of the $1/p$ term. In particular, the density of primes with $\delta_p(n)=1$ is $11/72$ when $n$ is not itself tetrahedral and $1/8$ when it is.

**Literature boundary.** [H. Uppal, Integral points on symmetric affine cubic surfaces](https://link.springer.com/article/10.1007/s00229-023-01498-z), Sections 5 and 9, already obtains the two splitting-field cubics and their compositum and proves everywhere local solubility and absence of an integral Brauer–Manin obstruction. The $h_n$ above is the depressed normalization of the general second cubic from his Lemma 5.7 (use $a=-1,b=0$, total $6n$, and translate by $-4$; the $X$ coefficient in the §9.3 display disagrees in sign with that specialization). We give a geometric slope derivation, identify the exact signed Picard constituent, compute the prime distributions, and express the earlier pole constant using Dedekind zeta functions. The prior [bad-prime formulas](https://github.com/eliottcassidy2000/math/blob/a2195afef8d952724e9aca95c241e797c17dd0c9/05-knowledge/results/pollock_ternary_bad_primes_complete_local_product_20261210.md) provided an independent elementary modular-solubility argument and exact local densities, not the first local-solubility theorem. None of these is an integral representation theorem.

## 1. The 18 other lines come with two independent labels

Work on $S_n:x_1^3+x_2^3+x_3^3-(x_1+x_2+x_3)w^2-6nw^3=0$. Its nine visible lines $L_{i,c}$, for $c$ a root of $f_n$, are given by $x_i=cw$ and $x_j+x_k=0$ for the other coordinates. For fixed $i$, the three lines form a plane section through a common point at infinity. For fixed $c$, the three lines again form a plane section, in $x_1+x_2+x_3=cw$.

Each visible line meets four other visible lines and six of the 18 remaining lines, using the classical census of ten lines meeting a line on a smooth cubic. A remaining line cannot meet two intersecting lines in the same plane section of the displayed kind: to do so it would either lie in their plane or pass through the intersection, where their plane is the tangent plane, again forcing it to lie there. Thus for each fixed index every remaining line meets at most one of the three visible lines of that index. Counting the 18 incidences shows exactly one. The three roots at those meetings are distinct, by applying the same tritangent argument with $c$ fixed. The meetings are affine, since a remaining line through the common point at infinity for index $i$ would lie in its tangent plane $x_j+x_k=0$.

Consequently a remaining line has an ordered label $(c_1,c_2,c_3)$ listing the roots. Along it, the affine sum $s=x_1+x_2+x_3$ takes the three distinct values $c_i$ at those meetings, hence is a parameter. Write
$$
x_i(s)=c_i+b_i(s-c_i).
$$
The conditions $\sum b_i=1$, $\sum b_i c_i=0$ force
$$
b_i=\frac13+\frac{u}{f'_n(c_i)}
$$
for one common parameter $u$: the identities $\sum1/f'_n(c_i)=\sum c_i/f'_n(c_i)=0$ follow by Lagrange interpolation. This parameter is unchanged by coordinate permutations and transforms naturally under arithmetic Galois.

Put $D=\operatorname{disc}(f_n)$. With $d_i=1/f'_n(c_i)$ one has $\sum d_i^2=6/D$, $\sum d_i^3=-3/D$, since $\prod f'_n(c_i)=-D$, $\sum f'_n(c_i)=3$ and $\sum d_i=0$. The cubic coefficient of the equation along the line vanishes, so $1/9+(6u^2-3u^3)/D=0$. Substituting $Y=3u-2$ gives $h_n(Y)=0$. Coordinate permutations are free and transitive on ordered labels, so there are three lines for each label. Distinct such lines have distinct $u$ (the affine equations determine the line), hence the three roots of $h_n$ each label one free coordinate-permutation orbit. This also gives the full arithmetic permutation structure of the 18 lines as ordered root lists of $f_n$ times roots of $h_n$.

## 2. Which sign appears in the Picard trace?

The visible span gives $\mathbf1\oplus U_f^{\oplus2}$ arithmetically, with $U_f$ the reduced permutation representation of $f_n$. Under coordinate permutations its nonconstant part is of standard type. Its orthogonal complement $V$ is the two-dimensional coordinate-sign part by the conic-pencil argument in the [previous proof](https://github.com/eliottcassidy2000/math/blob/b4c3802eaf434a148d781c019295702d7aac1f4b/05-knowledge/results/pollock_ternary_cubic_surface_picard_pole_20261210.md): a transposition negates $V$, so all do.

Order the roots as $(d,e,c)$. For each root of $h_n$, antisymmetrize the class of the line with that ordered root label by coordinate permutations. Changing the root order changes this class by its sign, so this construction gives a map from $\chi_D\otimes\mathbb Q[\mathrm{roots}(h_n)]$ to $V$. It has rank two and kills the twisted constant line, as follows. Fix the $z$ label $c$ and use the pencil through $L_{z,c}$. Its three residual finite singular fibers pair the lines with order $(d,e,c)$ and $(e,d,c)$; take their differences in that order. These span the anti-invariant subspace orthogonal to the other finite component difference $D_c=L_{x,c}-L_{y,c}$, and in particular contain $V$. Their sum is $-(D_d-D_e)$, where $D_i=L_{x,i}-L_{y,i}$: each difference has square $-4$, is orthogonal to the other two, and pairs to $+4$ with $D_d-D_e$. The latter pairing follows because the corresponding sections meet the components in the order prescribed by the first coordinate root. Antisymmetrization kills this visible standard vector. Thus
$$
V=\chi_D\otimes U_h
$$
globally, not merely after adjoining a root of $f_n$. Combining this with the projective cubic surface point formula and subtracting the fixed elliptic curve at infinity proves the stated density formula.

## 3. The leading density law

The translated polynomial $h_n(Z-1)$ has coefficients $1,-3,-9,9(108n^2-1)$. Its Newton polygon at 3 consists of one segment of slope $-2/3$: every root has $v_3(Z)=2/3$. It follows in particular that $h_n$ is irreducible and its cubic field is totally ramified at 3. The two discriminants are negative for $n\ge1$ and their quotient has square class $3(27n^2-1)=81n^2-3$, never a square. Their splitting fields are therefore disjoint: two $S_3$ fields with a common nontrivial Galois quotient would share the quadratic subfield, and the same argument excludes overlap when $f_n$ is reducible with quadratic splitting field. Thus independently $s_p$ takes $0,1,3$ with frequencies $1/3,1/2,1/6$. For non-tetrahedral $n$, so does $r_p$; for tetrahedral $n$, $r_p=1,3$ with frequency $1/2$ each. The sign $\epsilon_p$ is negative just when $r_p=1$.

Write $B_p=2(r_p-1)+\epsilon_p(s_p-1)$. Multiplying the independent Chebotarev probabilities gives:

| $B_p$ | $-3$ | $-2$ | $0$ | $1$ | $3$ | $4$ | $6$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Non-tetrahedral target, denominator 36 | 4 | 9 | 11 | 6 | 2 | 3 | 1 |
| Tetrahedral target, denominator 12 | 0 | 1 | 3 | 2 | 2 | 3 | 1 |

At good primes $|a_p|<p$, so exact equality $\delta_p=1$ requires both $B_p=0$ and $a_p=0$. The latter holds exactly at $p=2\bmod3$: the cube map is bijective there, while at $p=1\bmod3$ the Fermat curve has three rational flexes on a coordinate line (hence rational 3-torsion) and $p+1$ is not divisible by 3. The quadratic field $\mathbb Q(\sqrt{-3})$ is disjoint from the compositum. Indeed its three possible quadratic subfields have square classes $D,D_h,DD_h$ with $D_h=\operatorname{disc}(h_n)$. The third class is positive. For $D$, the necessary square $729n^2-3$ lies strictly between $(27n-1)^2$ and $(27n)^2$; for $D_h$, the necessary square $(243n^2-1)(27n^2-1)$ lies strictly between $(81n^2-2)^2$ and $(81n^2-1)^2$. Thus exact-neutral density is half the zero-column frequency.

## 4. Explicit zeta quotient

Let $K_f=\mathbb Q[X]/(f_n)$ (an étale product for a tetrahedral target), $K_h=\mathbb Q[Y]/(h_n)$, and $F_2=\mathbb Q(\sqrt D)$. The Artin $L$-function of the nonconstant Picard representation in the [ordinary product asymptotic](https://github.com/eliottcassidy2000/math/blob/a2195afef8d952724e9aca95c241e797c17dd0c9/05-knowledge/results/pollock_ternary_bad_primes_complete_local_product_20261210.md) is
$$
L(s,U_f^{\oplus2}\oplus V)=
\left(\frac{\zeta_{K_f}(s)}{\zeta_{\mathbb Q}(s)}\right)^2
\frac{\zeta_{K_hF_2}(s)\zeta_{\mathbb Q}(s)}
     {\zeta_{K_h}(s)\zeta_{F_2}(s)}.
$$
This is Artin formalism: the torsor twist on the $K_h$ permutation representation is the difference of the induced trivial representations for $K_hF_2$ and $K_h$; then remove the quadratic character on the constant line. This shows directly why the residual $V$ has no pole at one and makes the constant a Dedekind-zeta residue quotient times an absolutely convergent good-prime correction and explicit bad factors.

## Exact replay and inputs

For all 52 primes $5\le p\le251$ and every residue $n$, omit the two bad discriminants, convolve the histogram of $x^3-x$ three times at $6n$, and subtract the contribution from the fixed Fermat curve as in the density formula. Compare the resulting integer with the root-count expression from the two cubics. All 5,976 pairs matched, including 2,010 where $f_n$ had no root. To count the curve at infinity, use the histogram of cubes in the chart $z=1$ and the separate solutions of $x^3=-1$ in $z=0,y=1$. The proof, rather than these counts, gives the exact prime frequencies for fixed positive $n$.

* [Cauchy's four-node Frobenius census](https://github.com/eliottcassidy2000/math/commit/a947b84fef99689473d44bea1f9c3147f12a22af) inspired separating the labels and the sign field instead of assuming their arithmetic independence.
* [The March dihedral Galois-orbit audit](https://github.com/eliottcassidy2000/math/commit/136932d530c2ed4f71373e92d296f221b77b9fcc) suggested keeping the arithmetic permutation distinct from the visible geometric one.
* [June's cubic-residue symmetry split](https://github.com/eliottcassidy2000/math/commit/e2434dd8a23c5b1339494bc95d42bf42bb2404b5) and [the Moore literal triple rail](https://app.slack.com/archives/C0CR5PHT4LR/p1796934236029489) suggested using the actual labeled three-coordinate data, rather than only a spectrum, to read the sign.
