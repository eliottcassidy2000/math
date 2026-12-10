# Polarized Tate cutoffs: square classes versus the prescribed rational isometry

The [two independent Tate clocks](fermat_equal_height_independent_tate_congruence_clocks_20261210.md) counted abstract Galois isomorphisms of finite torsion modules. Requiring the Weil pairing to be preserved changes the coefficient-place answer. Requiring the *specific* rational polarized comparison to be integral changes it again.

## 1. Exact symplectic finite precision

Let $K/\mathbf Q_p$ contain $\mu_p$, and let $q,q'$ be positive-valuation Tate periods with nonzero Kummer classes modulo $p$. For $A=\mathbf Z/p^r$, choose Tate bases using the same compatible roots of unity, so both Weil pairings have the same standard symplectic matrix (with values in $A(1)$). The following criterion is for the Weil pairing, not a pairing up to a unit multiplier:
$$
E(q)[p^r]\cong E(q')[p^r]\ {\rm symplectically\ over}\ G_K
\quad\Longleftrightarrow\quad
[q']=u[q]\text{ in }K^\times/(K^\times)^{p^r},\ u\in (A^\times)^2 .
$$
Indeed a mod-$p$ nonzero Kummer class forces some upper-right Galois coefficient to be a unit, so every intertwiner is upper triangular as in the earlier proof. Its diagonal units $a,d$ give a scalar $a/d$ between the extension classes; preserving the Weil pairing imposes $ad=1$, hence $a/d=a^2$. Conversely choose $a$ with $a^2=u$ and set $d=a^{-1}$; the relation in cohomology supplies an upper-right entry making the matrix an intertwiner, without changing its determinant.

For a torsion shift of a fixed free Kummer vector of exact divisibility $B$, write the two torsion coordinates as $j,j+k$ in $\mathbf Z/p^s$, both primitive, and assume $k\ne0\bmod p^s$. Put $t=v_p(k)$ and
$$
\delta=\min\{a\in[1,s]:1+k/j\text{ is not a square modulo }p^a\},
$$
with $\delta=+\infty$ if there is no such $a$. Then the exact first symplectic distinction is
$$
\min(B+t+1,\delta).
$$
The free part requires $u=1\bmod p^{\max(r-B,0)}$ and the torsion part requires $u=1+k/j\bmod p^{\min(r,s)}$. Their compatibility fails first at $B+t+1$. Before that, a square solution exists unless the torsion residue itself is nonsquare: the more restrictive congruence is either the class $1$, which is square, or the torsion residue, whose square root can be lifted just as a representative to the higher ring. This reasoning also works at $p=2$, where $\delta$ can first occur at precision two or three. For odd $p$, the possible new obstruction is already modulo $p$, by lifting roots of units with derivative $2a$ a unit.

## 2. What this changes in the equal-height splice

At the coefficient place of $\mathbf Q(\zeta_p)$ the torsion shift is one generator, so $s=1$ and $k=1$. If $B\ge1$ and both torsion coordinates are primitive, the scalar test can first fail at $B+1$, but the symplectic test does so only when $(j+1)/j$ is a square modulo $p$. As $j$ ranges over units other than $-1$, this ratio ranges bijectively over $\mathbf F_p^\times\setminus\{1\}$. Exactly $(p-3)/2$ choices preserve the delayed symplectic clock; the other $(p-1)/2$ choices fail already at level one.

In particular the genus-zero equal-height family over $\mathbf Q(\zeta_5)$ still realizes arbitrary prescribed **polarized** cutoffs at both places: take $j=2$, giving ratio $3/2=4$ modulo 5. The split versus nonsplit choice gives coefficient cutoff one if wanted. At the away place, the two finite modules are both symplectically split before $1+v_5(n)$ (a unipotent coboundary change has determinant one), and at that level even abstract isomorphism fails. Over $\mathbf Q(\zeta_3)$ the primitive nonzero pair necessarily has ratio $-1$, nonsquare modulo 3; abstract matching there can wait arbitrarily long, but Weil-preserving matching in this primitive torsion configuration cannot pass level one. This distinction keeps the same height and the same rational polarized identification. The open middle-cusp choices and height cancellation are those of the [original global splice](https://github.com/eliottcassidy2000/math/commit/b3d056e7cb0b6e8e4a30732eab0e1cab4c718425).

## 3. An isometry can exist at finite precision without coming from the chosen isogeny

For the global cyclic degree-$p^2$ isogeny $\varphi$, the rational comparison $\varphi/p$ preserves polarization. Nevertheless its local Smith exponents at the two marked charts are $(-1,1)$ in the integral $p$-adic Tate lattices. At the end cusp $q\to q^{p^2}$, the Tate-module matrix of $z\mapsto z^{p^2}$ is $\operatorname{diag}(p^2,1)$, so division by $p$ gives $\operatorname{diag}(p,p^{-1})$. At the middle cusp $q\to\zeta_p q$, choose the target root $(\zeta_p q)^{1/p^r}=\zeta_{p^{r+1}}q^{1/p^r}$ compatibly. Applying $z\mapsto z^p$ to the source root gives the $p$th power of the target root times $\zeta_{p^r}^{-1}$. The matrix of $\varphi$ is thus $\left(\begin{smallmatrix}p&-1\\0&p\end{smallmatrix}\right)$, and $\varphi/p$ has determinant one and an entry of valuation $-1$. Over $\mathbf Z_p$ this gives the claimed Smith exponents at the middle cusp too. They do not grow with the cutoff.

Thus “there exists a symplectic finite identification” and “the designated polarized rational map carries the integral lattice” are different requirements, even on the same two global elliptic curves. This is a diagnostic for an absolute comparison category, not a construction of an absolute shtuka.
