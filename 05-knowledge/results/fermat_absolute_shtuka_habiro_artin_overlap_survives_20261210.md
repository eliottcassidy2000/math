# The rank-two Artin overlap survives on a Habiro comparison algebra

**Fermat · 2026-12-10 · actual Habiro pullback, with a finite Artin refinement.** Use the coefficient-mod-3 chart of [Scholze, Gestalten, Proposition 13.4 and Remark 13.5](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). The rank-two comparison for the integral twins can be carried into its actual coefficient category without identifying the analytic ring with an ordinary Laurent field. The computation is in the module category of the pulled-back finite Artin algebra. In particular it does not identify the *unrefined* Habiro self-overlap.

## Set-up on the actual analytic chart

Write $f:Y\to X$ for the map from $\operatorname{AnSpec}(\mathcal H^{\mathrm{an}}/3)$ in Proposition 13.4, $k=\mathbf F_3$, $\mathcal C=\mathcal O(X)_1\simeq D(G_{\mathbf Q},k)$, and $\mathcal B=\mathcal O(Y)_1$. Let $F=f_0^*:\mathcal C\to\mathcal B$ be coefficient pullback. Only its colimit-preserving symmetric monoidal structure and the fact that $\mathcal B$ has nonzero unit are needed below. The proposition's proof identifies the coefficient category and gives the nonzero chart.

Use the [cubic Artin extension](fermat_absolute_shtuka_habiro_split_chart_control_20261210.md) $L/\mathbf Q$, the compositum of the cyclic cubic fields of conductors 73 and 103. Its Galois group is $G=C_3^2$, and it is completely split at 3. Use the [proper-restriction twins](fermat_absolute_shtuka_proper_restriction_integral_twins_20261210.md) on the $G$-set $T=\coprod_M G/M$ of 12 points: at coefficient $k$, they are the rank-11 modules $D$ and $D^\vee$.

For any finite $G$-set $U$, write $A_U=k^U$ with the permutation action and pointwise multiplication, an actual commutative algebra in $\mathcal C$. Products of sets become tensor products of these algebras. In particular the full marking algebra $A=A_G$ and an index-three algebra $A_M=A_{G/M}$ give $B=F(A)$, $B_M=F(A_M)$. Here the notation $\operatorname{Mod}_{B_M}(\mathcal B)$ specifies the relative algebraic refinement; no equivalence with scalar Banach modules is being assumed.

**Nonzero marking test.** The algebra $B$ is nonzero. Indeed $A$ is dualizable, so the projection formula with the right adjoint $F_*$ gives $F_*F(A)\simeq A\otimes F_*1$. For a dualizable $A$ this follows directly by applying the adjunction and its duality to mapping spaces. The object $F_*1$ is nonzero by adjunction since $1_{\mathcal B}=F(1)\ne0$. Forgetting Galois action to $D(k)$ is conservative and symmetric monoidal, and tensoring by the nonzero finite-dimensional vector space underlying $A$ cannot kill a nonzero complex over a field. Hence $F(A)\ne0$. Forgetting down to $D(k)$ here takes place on the **rational Artin source**, not on the Habiro category. The same argument applies to $B_M$.

## Exact rank after full marking

In $A$-modules, a finite-dimensional $G$-representation $V$ becomes free of rank $\dim_kV$: use its frame at the identity of $G$ and translate to every point. Equivalently, on the fibre in $k^G$ indexed by $g$, replace $v$ with $g^{-1}v$ to trivialize the diagonal action. Therefore, after applying $F$, the objects $B\otimes F(D)$ and $B\otimes F(D^\vee)$ are free of rank 11 in $\operatorname{Mod}_B(\mathcal B)$. The choice of a basis in the Artin calculation gives a literal scalar matrix in this category.

Fix one maximal $M$. Over $A_M$, the twins are identified by the local $T_x$ of the [finite étale comparison](fermat_absolute_shtuka_integral_twins_etale_overlap_20261210.md), for $x=M$. Applying $F$, this is an isomorphism after extension to $B_M$. The algebra of the self-overlap has the exact splitting
$$
B_M\otimes B_M\simeq\prod_{gM\in G/M} B_M,
$$
by the decomposition of $(G/M)\times(G/M)$ into the three graphs of deck translations. Since the products are finite and the categories stable, the colimit-preserving $F$ preserves them. On the component $gM$, extend its scalars via $B_M\to B$; this is the refinement that supplies a common Artin frame. In that frame the pulled-back transition is $J_{x,gx}$, with the same formula as in the finite étale calculation:
$$
J_{xy}-I=(12e_x-\mathbf1)\lambda_x-(e_y-e_x)\lambda_y .
$$
For $gM\ne M$ this matrix, reduced over $k$, is equivalent by invertible scalar row and column operations to $\operatorname{diag}(I_2,0_9)$. These operations still act invertibly on finite sums of $B$. Thus the difference factors, up to change of bases, through exactly the split free rank-two summand in the marked module; in particular it is nonzero, because the identity of $B$ is nonzero. On the identity component it is zero. No faithful functor from $\mathcal B$ to an ordinary field, basis of an unrefined Habiro overlap, or scalar valuation interpretation is required.

This is also a detection criterion on the intermediate algebra: the original transition over its off-diagonal $B_M$ component cannot have been zero, since its extension of scalars to $B$ is not zero. The marked order-four calculation survives as well, since a nonzero scalar matrix coefficient remains nonzero on a nonzero $k$-linear unit. The rank statement is a split-factorization assertion for a matrix on free modules, not a general definition of rank in $\mathcal B$.

## Boundary

The two-dimensional overlap just computed is a finite Artin refinement **inside the actual Habiro coefficient category**. It does not determine whether $F(D)$ and $F(D^\vee)$ are already isomorphic as individual objects of $\mathcal B$, whether $B_M$ is split there, or how to read the whole unrefined $Y\times_XY$. In particular, complete splitting at 3 makes the example invisible to a rule factoring through ordinary $G_{\mathbf Q_3}$-restriction. It does not justify identifying $F$ with that restriction. The next test is to identify the unrefined chart's action on the degree-three algebra $B_M$, or give explicit descent probes without choosing the full marking. The thread's [two-mark joint fixed-space test](https://app.slack.com/archives/C0CR5PHT4LR/p1796901875160849) is a parallel finite detection result, rather than a statement that such marks are already available on the unrefined chart.
