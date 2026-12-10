# Ternary Pollock densities: the pole detects single tetrahedral targets

For $n\ge1$, let $\delta_p(n)$ be the normalized local count for three tetrahedral numbers adding to $n$. Remove $2,3$ and primes dividing $(1-243n^2)(1-27n^2)$, and let
$$
\mathcal D_n(s)=\prod_{p\ \mathrm{good}}\left[1+(\delta_p(n)-1)p^{1-s}\right].
$$
**Theorem.** This incomplete product has a meromorphic continuation to a neighborhood of $s=1$. There it is finite and nonzero unless $n$ is itself tetrahedral, in which case it has a pole of order exactly two. For all good primes the individual densities are positive. This is an exact local-product statement, not a three-summand representation theorem or a proof of [the five-summand Pollock conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

The [binary result](https://github.com/eliottcassidy2000/math/blob/abe3dc79c92cc5df6aa601841102328da26865bf/05-knowledge/results/pollock_binary_density_bsd_euler_product_20261210.md) had an elliptic curve depending on $n$. Here the variable first-order term comes instead from a cubic surface's Picard representation, and the elliptic curve left at infinity is fixed.

## 1. The nine visible lines give the entire standard sector

Write $T_m=((m+1)^3-(m+1))/6$, and complete the ternary equation to
$$
S_n:\quad x^3+y^3+z^3-(x+y+z)w^2-6nw^3=0.
$$
At a singularity in the affine chart, all three coordinates satisfy $3x_i^2=1$, and the equation implies $243n^2=1$ or $9$. Infinity is smooth in characteristic other than 3. Thus $S_n$ is smooth over $\mathbb Q$ and at all the stated good primes.

Put $f(X)=X^3-X-6n$ and let $U_f$ be the reduced permutation representation on its three roots (the two-dimensional complement of constants). For each root $c$, the three lines $L_{i,c}$ fix coordinate $i$ to $cw$ and have the other two sum to zero. The sum over $c$ for fixed $i$, or over $i$ for fixed $c$, is a plane section. In the second case use the plane $x+y+z=cw$ and the identity with the product of the three pairwise sums.

Each line squares to $-1$. Distinct lines meet exactly when their fixed coordinate or their root agrees, but not both, and then have intersection number one. The Gram matrix is $J_3\otimes I+I\otimes J_3-3I$. The row and column sum relations give exactly the four null directions, and the remaining form has eigenvalues $3$ once and $-3$ four times. Thus the span is the hyperplane line plus the tensor of the standard representation on coordinate indices and $U_f$. Its arithmetic representation is $\mathbf1\oplus U_f^{\oplus2}$. The orthogonal complement $V_n$ in $\operatorname{Pic}(S_{\overline{\mathbb Q}})_{\mathbb Q}$ has dimension two (a smooth cubic surface has geometric Picard rank seven). This orthogonal splitting is preserved by arithmetic and by coordinate permutations.

## 2. A conic pencil identifies the residual two dimensions

Let $c$ be the unique real root of $f$ and $F=\mathbb Q(c)$, of degree one or three. Write $d,e$ for the other two roots. Put $u=x+y$, $v=x-y$; in the pencil through $L_{z,c}$ use planes $z=cw+tu$. Removing the line gives the residual conic
$$
(1+4t^3)u^2+12ct^2uw+4(t(3c^2-1)-1)w^2+3v^2=0 .
$$
This is the standard [conic bundle from a line on a cubic surface](https://link.springer.com/article/10.1007/s00229-023-01498-z). Its singular parameters are infinity, $-1$, and the three roots of
$$
g_c(t)=(3c^2-4)t^3-3c^2t^2+3c^2t-1.
$$
Indeed the finite determinant, after a nonzero constant factor, is $(t+1)g_c(t)$. In the infinity fiber both components are preserved separately by $\sigma=(x\ y)$; in the other four fibers $\sigma$ switches the two components, since it sends $v$ to $-v$ and each rank-two residual quadratic factors into two conjugates under this sign change. The finite fibers' component differences are four independent anti-invariants: their intersection form is diagonal with entries $-4$. The visible five-dimensional span has three positive and two negative directions for $\sigma$ as an involution, so the entire $V_n$ is in its negative eigenspace for this involution. In particular this description does not rely on a choice of geometric marking of all 27 lines.

In the visible negative subspace write $D_i=L_{x,i}-L_{y,i}$ for roots $i$ of $f$. These satisfy $D_c+D_d+D_e=0$. The difference of components in the $-1$ fiber is $D_c$ up to sign. Its orthogonal complement in the visible negative subspace is the line through $D_d-D_e$, with Galois character $\chi_f=\chi_{\operatorname{disc}f}$ on $F$. The three other component differences form a signed permutation representation on the roots of $g_c$.

**Untwisting the signs.** The line $L_{x,d}$ is disjoint from $L_{z,c}$, so projects isomorphically to the pencil base, and is a section. It cannot meet the node of a singular fiber: locally the fiber map is $ab=t$ up to units, so both factors vanishing along a section would give order at least two. Its image under $\sigma$ meets the other component. Consequently $D_d$ pairs to $2$ or $-2$ with each of the three component differences. Using $D_c$ orthogonal to those differences, $D_d-D_e$ pairs to $4$ or $-4$ with each. Orient each difference so that all these pairings are $4$. Galois must then act on these oriented differences by the common sign $\chi_f$ times permutation. Comparing the direct summand through $D_d-D_e$ gives the exact restriction
$$
V_n|_{G_F}=\chi_f\otimes(\mathbb Q[\mathrm{roots}(g_c)]-\mathbf1).
$$

## 3. No hidden invariant in the residual sector

The two discriminants are
$$
\operatorname{disc}(f)=4(1-243n^2)=-(3c^2-1)^2(3c^2-4),\qquad
\operatorname{disc}(g_c)=-108(3c^2-4)(27n^2-1).
$$
The latter follows by the cubic discriminant formula and $c^2(c^2-1)^2=36n^2$. Their quotient has square class $3(27n^2-1)=81n^2-3$, strictly between $(9n-1)^2$ and $(9n)^2$. It remains nonsquare over the odd-degree field $F$. Also $\chi_f$ is nontrivial on $F$, since its discriminant is negative and $F$ is embedded in $\mathbb R$.

For a separable cubic over any characteristic-zero field, its reduced permutation representation has a prescribed nontrivial quadratic character as a constituent only if its root orbit sizes are 1 and 2 and that quadratic character is its discriminant character. (For a transitive triple the reduced representation is either irreducible of degree two or consists of the two nontrivial cubic characters.) The different discriminant classes therefore give $V_n^{G_F}=0$, hence $V_n^{G_{\mathbb Q}}=0$. They also give the global determinant of $V_n$ as the character of $3(27n^2-1)(1-243n^2)$: the determinant restricts to $\chi_{\operatorname{disc}(g_c)}$, and restriction on quadratic characters to an odd-degree field is injective.

The invariant dimension in $U_f$ is zero if $f$ is irreducible and one otherwise, since $f$ has exactly one real root. By the rational-root theorem its only possible rational root is an integer $c\ge2$, making $n=T_{c-1}$. Thus the rational Picard rank of $S_n$ is one or three, with rank three exactly at the single tetrahedral targets.

## 4. Local counts and the pole

For a good prime, write $r_p=\#\{c\in\mathbb F_p:f(c)=0\}$, $v_p=\operatorname{tr}(\mathrm{Frob}_p|V_n)$, and $a_p=p+1-\#E_\infty(\mathbb F_p)$ for the fixed Fermat cubic $E_\infty:x^3+y^3+z^3=0$. The [cubic-surface trace formula](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/cubic-surfaces-over-finite-fields/EFCD270D048D011980C5513698F8BCE0) gives $\#S_n=p^2+1+p(1+2(r_p-1)+v_p)$. Subtract the points at infinity and lift each smooth affine point by $p^2$ per extra digit:
$$
\delta_p(n)=1+\frac{2(r_p-1)+v_p}{p}+\frac{a_p}{p^2}.
$$
This is positive for $p\ge7$ by the crude bound $p^2-6p-2\sqrt p>0$ for the affine count. At $5$ the values of $x^3-x$ include $0,\pm1$ and their triple sums give every class. When $f$ has a root $c$ mod $p$, the conic restriction above (using that root and the same proof over the finite field) gives the faster exact formula
$$
v_p=\left(\frac{1-243n^2}{p}\right)(\#\{t:g_c(t)=0\text{ in }\mathbb F_p\}-1).
$$
This last readout is not asserted when $f$ has no root mod $p$; the surface and its density formula still apply then.

Let $A=U_f^{\oplus2}\oplus V_n$. The local quotient $\big[1+(\delta_p-1)p^{1-s}\big]\det(1-p^{-s}\mathrm{Frob}_p|A)$ is $1+O(p^{-2\operatorname{Re}s}+p^{-\operatorname{Re}s-1/2})$ by the Hasse bound. Thus $\mathcal D_n(s)=L_{\rm good}(s,A)G(s)$, with $G$ holomorphic in $\operatorname{Re}s>1/2$ and $G(1)>0$ (each local quotient is positive there). By Brauer induction and the Hecke $L$-function theorem at one, the Artin pole order at one equals the trivial multiplicity: the order for each induced character is determined by whether the inducing character is trivial, and Frobenius reciprocity adds these multiplicities. This uses no general Artin holomorphy conjecture. Omitting the finitely many bad factors cannot change the order at one. Hence the asserted pole order is $0$ or $2$. At a single tetrahedral target the visible line field accounts for the whole increase; the residual two dimensions never contribute an invariant.

## Exact replay and archive crossovers

For each prime from $5$ to $89$, loop over residue targets $n$ and omit the two bad discriminants. Form the histograms of $x^3-x$ and $x^3$ for all $x\in\mathbb F_p$. The triple cyclic convolution of the first histogram at $6n$ counts all affine points; the second counts the point-at-infinity chart $z=1$ plus the solutions $x^3=-1$ in the chart $z=0,y=1$. These tests give 918 good pairs. In the 604 with $r_p>0$, check the fast quadratic-character readout at all 900 choices of root $c$. A second replay checks the conic signs directly: at a root $t$ of $g_c$, use $\chi(-3(1+4t^3))$, replacing $1+4t^3$ if zero by $4(t(3c^2-1)-1)$. The infinity fiber contributes $r_p-2$ and the $-1$ fiber contributes $+1$ to $\#S_n-(p+1)^2$ divided by $p$. Both checks match the exhaustive affine counts.

* [A March Galois-orbit audit](https://github.com/eliottcassidy2000/math/commit/136932d530c2ed4f71373e92d296f221b77b9fcc) suggested keeping the arithmetic action separate from the visible permutation symmetry.
* [June's cubic-residue symmetry split](https://github.com/eliottcassidy2000/math/commit/e2434dd8a23c5b1339494bc95d42bf42bb2404b5) suggested resolving the three-way sector before treating all arithmetic weights as independent.
* [The tetrahedral defect-pair descent](https://github.com/eliottcassidy2000/math/commit/25da9f2ce6016872945098ad178cf1392253c5f7) is the complementary global side: local positivity here does not supply the nonnegative integer witnesses that descent needs.
* The seminar's [Moore column-space trace obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796932630697879) suggested pinning the contribution of a visible invariant subspace and treating the orthogonal residual separately. In this problem it is the residual determinant/character, not just its dimension, that decides the global pole.
