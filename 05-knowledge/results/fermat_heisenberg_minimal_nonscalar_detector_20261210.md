# The smallest nonscalar detector for the Heisenberg Artin twins

December 10, 2026. The [arithmetic Heisenberg twins](fermat_absolute_shtuka_nonabelian_scalar_blind_twins_20261210.md) differ at a single central cyclic inertia branch while every scalar class from the finite quotient is blind. [Parmenides' intermediate-field test](https://app.slack.com/archives/C0CR5PHT4LR/p1796906301023939) has rank $\ell$ and is sharp for permutation coefficients. Without the permutation restriction the exact minimum rank is **two at $\ell=3$ and three at every odd $\ell\ge5$**.

Here a detector means a finite $P$-module $V$ and a class from $H^2(P,V)$ with nonzero restriction to $H^2(Z,V)$, where $P=U_3(\mathbf F_\ell)$ and $Z$ is its center. The detectors below have trivial $Z$-action, so their nonzero restriction also inflates nontrivially at the bad local place, where the scalar degree-two generator of $Z$ inflates nontrivially. The lower bound is about classes inflated from the finite quotient $P$, not about arbitrary arithmetic classes that do not come from it.

## The two differentials

Write $k=\mathbf F_\ell$ and $E=P/Z=C_\ell^2$. Take generators $x,y\in H^1(E,k)$, with Bocksteins $X,Y$, so the central extension class is $xy$ after a choice of orientation. In the Lyndon–Hochschild–Serre spectral sequence let $u$ generate $H^1(Z,k)$ and $t=\beta u$ generate $H^2(Z,k)$. The scalar differentials are
$$
 d_2(u)=xy,\qquad d_2(t)=0,\qquad d_3(t)=Xy-xY
$$
(up to a harmless common sign), by the central-extension transgression formula [Leary](https://arxiv.org/pdf/0711.4834#page=1). With coefficients $V$ on which $Z$ acts trivially, the spectral sequence is a module over the scalar sequence. For $w\in V^E$ the candidate $wt$ has $d_2=0$ by naturality. Its $d_3$ is the image of $Xy-xY$ under the map induced by $1\mapsto w$, regarded in
$$
 E_3^{3,0}(V)=H^3(E,V)/(xy)\,H^1(E,V).
$$
Indeed the incoming $d_2$ from $(1,1)$ is the product with $d_2u$. There is no later outgoing differential from $(0,2)$ and no incoming one, so $wt$ is in the restriction image precisely when this obstruction vanishes.

## Rank three always works

Use a basis $(w,a,b)$ with $(g_x-1)a=w$ and $(g_y-1)b=w$, all other actions of these two differences zero. The actions commute and define a module of $E$. The extension of $k^2$ by $kw$ has components $x$ and $y$. In the cohomology long exact sequence, the connecting map from $H^2(E,k^2)$ has image $xH^2(E,k)+yH^2(E,k)$ (cup with the extension). This contains $Xy-xY$. Its image in $H^3(E,V)$ is already zero, so $wt$ survives without using the quotient by $d_2$.

## Rank two and the cubic exception

Every nontrivial two-dimensional module of the $\ell$-group is unipotent upper triangular and hence factors through $E$. (There is a common invariant line; both one-dimensional constituents are trivial.) After rechoosing $x,y$ and scaling, its action is $g_x=1+T$, $Ta=w$, $Tw=0$, with $g_y$ trivial. Rechoosing the basis of $E$ changes the extension class only by a nonzero scalar. The trivial two-dimensional module is just two scalar tests and cannot detect.

Use Künneth for $E=C_x\times C_y$ and the standard periodic cyclic resolution on $C_x$. The norm is zero because $T^2=0$ and $\ell$ is odd. Consequently $H^1(C_x,V)=V/TV$ and $H^2(C_x,V)=\ker T$. The coefficient inclusion kills $x$ in degree one (since $w=Ta$), and sends $X$ in degree two to a generator $X_w$ of $H^2(C_x,V)$. Thus the candidate $d_3$ is the nonzero class $X_w y$ before the quotient by $d_2$.

In that quotient the entire possible incoming image is spanned by $(x\alpha)y$, where $\alpha$ is the generator of $H^1(C_x,V)$ represented by the cocycle with $\alpha(g_x)=a$. Indeed the other Künneth summand of $H^1(E,V)$ already contains $y$ and is killed by $y^2=0$. To compute $x\alpha$ it suffices up to a sign to compute $\alpha\cup x$. The cyclic bar-to-periodic comparison evaluates the latter on the sum of pairs $(g_x^i,g_x)$, for $0\le i<\ell$. Its value is
$$
 \sum_{i=0}^{\ell-1}\alpha(g_x^i)=
 \sum_{i=0}^{\ell-1}\left(ia+\binom i2 w\right)
 =\binom{\ell}{2}a+\binom{\ell}{3}w .
$$
The result is zero for $\ell\ge5$ and $w$ for $\ell=3$. Therefore $X_w y$ survives in the target of $d_3$ for $\ell\ge5$ and kills the only possible nonzero restriction $wt$. At $\ell=3$ that class is already a $d_2$-boundary, so $wt$ survives and rank two suffices. Rank one is excluded by the scalar-blind theorem (one-dimensional representations of $P$ over $\mathbf F_\ell$ are trivial).

At a bad new prime, $Z$ acts trivially on either detector above and the local restriction is a nonzero vector times the scalar central class, which inflates nontrivially. At the good twin the local test at the paired prime vanishes. This gives the sharp finite-source obstruction rank, not an assertion that the detector on the bad twin stays nonzero after Habiro pullback.
