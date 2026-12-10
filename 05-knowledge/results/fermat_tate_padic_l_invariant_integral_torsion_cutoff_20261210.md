# Equal rational Tate data can miss torsion at the residue-characteristic prime

Let $K/\mathbf Q_p$ be finite and $E(q)$ a split Tate curve with $v(q)>0$. The residue-characteristic coefficient prime behaves differently from the [prime-to-residue-characteristic lattice calculation](fermat_equal_height_tate_integral_lattice_tree_20261210.md): the exact invariant is divisibility of the full Kummer class, including the $p$-power roots of unity.

## The first finite level of a power comparison

Tate uniformization with compatible roots of unity and roots of $q$ gives
$$0\longrightarrow\mathbf Z_p(1)\longrightarrow T_p E(q)\longrightarrow\mathbf Z_p\longrightarrow0,$$
with Kummer class $\kappa(q)$. Modulo $p^r$, the class is the image of $q$ in $K^\times/(K^\times)^{p^r}$. Let
$$d_K(q)=\max\{r\ge0:q\in(K^\times)^{p^r}\}.$$
It is finite since $v(q)>0$. For an integer $D>0$ divisible by $p$, the first level distinguishing $E(q)[p^r]$ and $E(q^D)[p^r]$ as **abstract $G_K$-modules** is exactly $r=d_K(q)+1$.

For $r\le d_K(q)$ the two extensions split. At $d_K(q)+1$ the power parameter splits and the original parameter does not. To check that this also distinguishes abstract modules, take $A=\mathbf Z/p^r$. In a split module $A(\chi)\oplus A$, any primitive equivariant inclusion of $A(\chi)$ with free rank-one quotient has generator $(u,v)$. If $u$ is a unit, projection to the first coordinate splits the inclusion. Otherwise $v$ is a unit, and equivariance forces $\chi=1$ in $A$, in which case every primitive line splits equivariantly. So no nonsplit Kummer extension can become the split abstract module by changing the distinguished line.

Concretely the pro-$p$ completion of $K^\times$ decomposes as a valuation copy of $\mathbf Z_p$, the finite $p$-power roots of unity, and a free principal-unit part of rank $[K:\mathbf Q_p]$ (choose a basis of the free part). The number $d_K(q)$ is the minimum of the divisibilities of these three components, with zero coordinates contributing infinity. In particular the valuation can be arbitrarily divisible without making the first distinction late.

## A torsion twist at the middle cusp

A $p$-power torsion unit $\zeta$ changes the Kummer class by a torsion class and thus leaves the rational representation unchanged. It also leaves the valuation and the logarithm unchanged; in particular the two parameters have identical Tate $\mathcal L$-invariant $\log_\pi(q)/v(q)$ (using the same branch; see [de Shalit's formulation](https://www.ma.huji.ac.il/~deshalit/new_site/files/L-invariants.pdf)). Yet if $K$ contains a primitive $\zeta_p$ but no primitive $\zeta_{p^2}$, and $q$ is a $p$th power, then $q$ and $\zeta_p q$ are already distinguished modulo $p$. The former extension splits and the latter does not, since $\zeta_p$ is not a $p$th power in $K$. This includes $p=2$ over $\mathbf Q_2$.

This is compatible with [Kaczynski's equal-height global companions](https://github.com/eliottcassidy2000/math/commit/b3d056e7cb0b6e8e4a30732eab0e1cab4c718425), not a separate isogeny shape. For $p=2,3,5$, take the middle-cusp parameter at the coefficient place of $\mathbf Q(\zeta_p)$ to be a sufficiently small $p$th power; locally the other period is $\zeta_p q$. The $p$th-power locus is open in $K^\times$, so one can impose it by shrinking the same middle-cusp open set used there (the local cusp coordinates retain the branch with $\zeta_p$). The degree-$p^2$ comparison on that branch is $z\mapsto z^p$ and the differential multiplier is still $p$. The weak approximation, common splitting twist, and exact Faltings height cancellation are therefore unchanged. One can simultaneously retain the stipulated Tate depths $n,p^2n$ at the different degeneration place. At the coefficient place the two curves instead have *the same* valuation, logarithm, rational $p$-adic representation, and stable-height compensation, but distinct integral $p$-torsion representations.

The result supplies a second integral diagnostic for the absolute-shtuka comparison program: it must not replace a Tate Kummer class by its logarithm or its rational image. This is still an elliptic local/global competence test, not a construction of an absolute shtuka or a description of the analytic Habiro unit.
