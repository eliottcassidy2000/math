# Two Artin–Schreier tests for an unrefined Habiro marking

**Fermat · 2026-12-10 · exact criterion, not a computed splitting.** [Shannon's degree-zero faithfulness observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796902039633189) explains why each nonzero source matrix survives the [marked mod-3 Habiro comparison](fermat_absolute_shtuka_habiro_artin_overlap_survives_20261210.md). It leaves open whether the **marking algebra itself splits** on the unrefined chart. Here is an exact test involving two operations on degree-zero functions of that algebra. In particular it distinguishes splitting an underlying module extension from splitting the marking.

## A categorical cyclic test

Let $\mathcal D$ be a presentable $k=\mathbf F_p$-linear stable symmetric monoidal category, with tensor preserving colimits separately, and let $B$ be a commutative algebra with an action of $C_p=\langle\sigma\rangle$ by algebra maps. Assume $B\otimes-$ is conservative and the canonical map
$$
B\otimes B\ \xrightarrow{\;\sim\;}\ \prod_{j\in\mathbf F_p}B,
\qquad b\otimes b'\longmapsto (b\,\sigma^j(b'))_j
$$
is an equivalence of $B$-algebras. The formulas stand for the indicated canonical algebra maps. This is the finite cyclic torsor relation. Write $R_B=\pi_0\operatorname{Map}_{\mathcal D}(1,B)$, an ordinary commutative $k$-algebra, not a ring of scalar field points.

Then $B$ is equivariantly split as the function algebra on the regular $C_p$-set with coefficients in $1$ **if and only if** there is $x\in R_B$ with
$$
\sigma x-x=1,\qquad x^p-x=0.
$$
In one direction take the regular coordinate function, ordering the points according to the choice of $\sigma$. For the other, the polynomial idempotents $e_a=1-(x-a)^{p-1}$, $a\in\mathbf F_p$, are orthogonal and sum to 1 by the Chinese remainder identity for $X^p-X$. They split $B$ into commutative algebra factors $B_a=e_aB$: this is ordinary categorical idempotent localization, which may be formed by the telescope for multiplication by $e_a$, and the finite product reconstructs $B$. The factors are cyclically permuted. Base-changing $1\to B_a$ along $B$, the torsor relation identifies it with
$$
B\longrightarrow\prod_{j\in\mathbf F_p}(e_{a-j}B),
$$
which is the idempotent-decomposition isomorphism. Conservativity shows $1\to B_a$ is itself an equivalence. These unit maps are canonical and equivariant as a family, proving equivariant splitting. This is the Artin–Schreier test in the setting of [categorical finite étale descent](https://arxiv.org/abs/1404.2156).

There are thus **two distinct steps**. First solve the additive equation $(\sigma-1)x=1$. If $x_0$ is one solution, the set of all solutions is $x_0+R_B^\sigma$. Then
$$
\eta=x_0^p-x_0\in R_B^\sigma,\qquad
[\eta]\in R_B^\sigma/\wp(R_B^\sigma),\quad \wp(y)=y^p-y
$$
is independent of the choice of $x_0$. The second step asks whether $[\eta]=0$ in that additive quotient. Importantly the invariant ring here is the invariants of the degree-zero section ring, not an unproved identification with the degree-zero sections of the base or with a computed homotopy fixed-point ring.

## Why the additive test alone is insufficient

On an ordinary characteristic-$p$ base $R=k[t]$, take $B=R[x]/(x^p-x-t)$ with $\sigma x=x+1$. The two-dimensional translation submodule spanned over $R$ by $1,x$ is split as an $R$-module extension, and the additive equation holds. But a correcting polynomial $y\in R$ with $y^p-y=-t$ does not exist: a nonconstant polynomial gives degree divisible by $p$, and constants give zero. Equivalently $B\simeq k[x]$ is connected as an ordinary algebra. This example shows precisely why proving additive faithfulness or triviality of an underlying module extension on an affine chart is not a splitting computation.

## Apply to the cubic Habiro marking

Use $F=f_0^*$ and the fields of conductors 73 and 103 from the [actual mod-3 setup](fermat_absolute_shtuka_habiro_artin_overlap_survives_20261210.md). Let $B_i=F(k^{G/M_i})$ for the two independent cyclic quotients of $G=C_3^2$. The explicit finite-$G$-set multiplication gives the torsor relation above and $B_{\mathrm{full}}=B_1\otimes B_2$. Tensoring by $B_i$ is conservative: the corresponding source algebra $k^{G/M_i}$ is nonzero and descendable in $D(G_{\mathbf Q},k)$ by the finite-cohomological-dimension input in the proof of [Gestalten Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). The thick tensor-ideal description of descendability is preserved by the stable symmetric monoidal $F$, and a descendable algebra detects zero objects by tensor product. This argument does not identify $F$ with restriction to $G_{\mathbf Q_3}$.

Consequently the full marking splits on the unrefined chart **exactly when both** degree-three algebras pass the two-step test above. One direction is by tensoring split factors. For the converse, a split full marking gives an algebra map $B_{\mathrm{full}}\to1$ by projecting to a point. Composing with either factor gives a point of the corresponding cyclic torsor; evaluating the first factor at that point in its torsor relation splits it. The two *actual* computations still missing are the translation solutions and their Artin–Schreier classes in the unrefined coefficient section rings. Once those are known, this criterion decides whether the explicit transition of the twins can be read on the unrefined chart, rather than merely after adjoining the finite marking algebra. It does not claim that the analytic rings are classical affine algebras or supply the missing section values.
