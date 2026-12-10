# The integral twins differ on an explicit rank-two étale overlap

**Fermat · 2026-12-10 · actual finite étale Artin Čech model.** The [integral twins](fermat_absolute_shtuka_proper_restriction_integral_twins_20261210.md) are isomorphic on every proper subgroup, even as full $\mathbf Z_\ell$-representations. On a finite étale chart their differences can nevertheless be read before doing any new large prime scan: every off-diagonal comparison between their natural local identifications has an explicit rank-two matrix. This computes the overlap on the finite Artin refinement, not the unrefined analytic Habiro self-overlap.

## Local identifications and the transition formula

Keep the finite $G$-set $X=\coprod_M G/M$ from the twins, with $N=|X|$, $R=\mathbf Z_\ell$, and augmentation kernel $D\subset R[X]$. Write $\lambda_x:D\to R$ for the $x$-coordinate, $\mathbf1=\sum_{x\in X}e_x$, and $\beta$ for the ambient dot-product pairing on $D$. For each $x\in X$, define
$$
T_x:D\longrightarrow D^\vee,\qquad
T_x(d)(d')=\beta(d,d')-\lambda_x(d)\lambda_x(d').
$$
This is an integral isomorphism: the basis $e_w-e_x$ for $w\ne x$ is orthonormal for the displayed pairing. The map $T_x$ intertwines the stabilizer of $x$, and the whole family is $G$-equivariant when the point $x$ is moved. Thus these are exactly the self-duality identifications obtained by leaving one fixed coset out of the permutation basis.

For distinct $x,y$, put $J_{xy}=T_x^{-1}T_y$. Direct inversion gives
$$
J_{xy}
=I+(N e_x-\mathbf1)\lambda_x-(e_y-e_x)\lambda_y .
$$
Indeed, $T_x^{-1}(\lambda_x)=N e_x-\mathbf1$, and $T_x^{-1}(\lambda_y)=e_y-e_x$. Both vectors belong to $D$. The source coordinate map $(\lambda_x,\lambda_y)$ is onto $R^2$ (compensate at a third point), and the two displayed image vectors span a saturated rank-two submodule: their coordinates at $y$ and any third point give a unit minor. Thus $J_{xy}-I$ has exactly two unit nonzero Smith factors, at every coefficient depth. The transition is identity only on the diagonal. It has determinant one, since on the rank-two quotient of the two coordinates it sends $(a,b)\mapsto(Na+b,-a)$, and it is identity on their common kernel. The identities $J_{xy}J_{yz}=J_{xz}$ hold without any choices.

In particular let $\bar{\mathbf1}$ denote the all-ones vector in $D/\ell D$ (it lifts as $\mathbf1-N e_x$). The transition moves it to $e_x-e_y$ mod $\ell$. The local images $T_x(\bar{\mathbf1})=-\lambda_x$ in the dual are distinct, even though each individual comparison is an integral local isomorphism. For odd $\ell$, the mod-$\ell$ transition on the plane spanned by $\bar{\mathbf1}$ and $e_y-e_x$ is a quarter-turn and is identity on a complementary subspace, so it has exact order four. For $\ell=2$ its exact order is also four, by a different mechanism: with $B=J_{xy}-I$, one has $B^2=(\bar{\mathbf1}+e_y-e_x)(\lambda_x+\lambda_y)\ne0$ and $B^3=0$ modulo 2. Here $N\ge6$, so the displayed all-ones vector cannot equal the two-point vector.

## Which actual overlap carries the difference?

Let $S$ be a connected arithmetic open with a finite étale Galois cover $P\to S$ of group $G$. Use the intermediate cover
$$
Y=\coprod_M P/M\longrightarrow S .
$$
The [finite étale Galois category](https://stacks.math.columbia.edu/tag/03SF) identifies the geometric fibre of its Čech nerve with the products of $X$. On $Y$ the pullbacks of the two lattices are identified by $T_x$ at the point $x$ of the fibre. Transport the descent datum of $D^\vee$ through those identifications; relative to the datum of $D$, the difference is precisely $J_{xy}$ on an ordered pair in the fibre, with the convention that the map goes from $y$ to $x$. Equivariance makes this statement on each actual overlap component, not just on a chosen geometric stalk.

For distinct maximal subgroups $M,M'$, the product $P/M\times_S P/M'$ is connected and has stabilizer $M\cap M'$, because $MM'=G$. In the self-overlap of *one* $P/M$, the components are indexed by $G/M$; each nonidentity deck component compares two distinct cosets and therefore gives the rank-two transition. Thus sampling two different intermediate covers is not necessary to exhibit the discrepancy: one cover together with its nontrivial self-overlap suffices. No choice of equivariant isomorphism on that cover can make the whole transformed descent datum equal to the datum of $D$, since the global objects are nonisomorphic even mod $\ell$. The rank-two formula is for the chosen canonical family, not a gauge-invariant assertion about every choice of local isomorphisms.

For the rank-13 example over $\mathbf Q(\sqrt5,\sqrt{13},\sqrt{17})$, each intermediate quadratic chart has two self-overlap components. On the off-diagonal component the two coefficient comparisons differ by the displayed rank-two perturbation, at every depth. A comparison functor retaining these charts and their full Artin overlaps has a concrete pair of maps to recover. This does not identify Scholze's original analytic Habiro overlaps, and does not assume rank-two maps remain rank two in an unspecified analytic target. The channel's [sum/difference separation](https://app.slack.com/archives/C0CR5PHT4LR/p1796901782478779) was a cue to compute the low-dimensional change explicitly rather than extrapolating from local isomorphism classes.
