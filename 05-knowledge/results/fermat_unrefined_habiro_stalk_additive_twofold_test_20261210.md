# The Habiro stalk and an additive certificate for exact threefold descent

December 10, 2026. [Heraclitus's threefold bound](https://github.com/eliottcassidy2000/math/commit/b5c422e317d1cef9583f9c31c326557e475ce74e) applies to the actual unrefined algebra of [Scholze, Gestalten, Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). This note identifies its ordinary cohomology as a filtered stalk and gives a single additive test sufficient to show the bound is *sharp*. Neither claim assumes that the analytic functor is local restriction.

Write $k=\mathbf F_\ell$, $G=G_{\mathbb Q}$, $\mathcal C=D(G,k)$, and let $F$ be the actual symmetric monoidal realization with right adjoint $R$. Set $A=R1$, with its unit $k\to A$.

## A filtered stalk of analytic sections

For an open subgroup $U\le G$ put $B_U=k^{G/U}$, the finite regular functions on the transitive set (not necessarily a Galois field when $U$ is not normal). Then there are canonical identities on underlying vector spaces
$$
 H^i(A)=\varinjlim_{U\le_{\rm open}G}
          \operatorname{Hom}_{\mathcal C}(B_U,A[i])
       =\varinjlim_U \operatorname{Hom}(1,F(B_U)[i]).
$$
For the first identity use a K-injective complex of discrete modules for $A$. Restriction to an open subgroup preserves K-injectives, since its left adjoint is exact finite-index induction. Shapiro identifies the mapping complex from the permutation object with the $U$-invariants of that complex. The filtered colimit of those termwise invariants is the entire underlying complex (every vector is fixed by an open subgroup). Exactness of filtered colimits gives the identity, with no boundedness assumption on $A$. For the second identity use adjunction and the canonical duality of $B_U$: the trace pairing of the permutation algebra identifies it with its dual and is preserved by $F$. Under that self-duality the transfer map $B_V\to B_U$ for $V\le U$ becomes pullback $B_U\to B_V$ on regular functions. Thus the displayed direct system really is transition by finite étale refinements, not by norm maps. The conjugation maps recover the discrete $G$-action on the colimit. The same argument works with the cofinal set of finite Galois refinements.

In particular cohomological nonnegativity of $A$ can be established by negative-degree vanishing on the unit section complexes of a cofinal tower of these analytic refinements. More precisely it is equivalent to every negative-degree class at every finite stage dying at some later stage. This is a statement about the *actual* finite étale pullbacks; it does not deduce their connectivity from arithmetic connectivity. The general background on continuous profinite cohomology is [Stacks, Section 64.28](https://stacks.math.columbia.edu/tag/03VI).

## Direction of the unit-square comparison

Suppose $F(B)$ is an arithmetic permutation algebra whose realized unit admits a retraction as an object, $F(B)\to1$. Adjunction gives a map $B\to A$ under $k$, without requiring it to preserve multiplication. Therefore the fiber $\operatorname{fib}(k\to B)$ maps to $\operatorname{fib}(k\to A)$ under their maps to $k$. If the square of the latter fiber map were zero, the square for $B$ would also be zero. Thus a single realized additive retraction of an arithmetic **exponent-three** marking makes the actual Habiro exponent exactly three by the existing upper bound. Equivalently, by permutation duality it suffices to find a trace-one section on that analytic finite étale cover.

The direction is essential: a map $A\to B$ under the unit, with exponent at most two for $B$, proves an **upper** bound of two instead. When actual maps of geometric charts over the base are available and induce these comparison maps, a map *from the Habiro chart to the finite chart* gives the lower-bound direction, while a map *from the finite chart to the Habiro chart* gives the upper-bound direction. A realized additive splitting does not give the latter direction.

## A concrete test and the consequence of a local-only model

At $\ell=3$ use the cyclic cubic field of conductor 103. It splits at 3 because $3^{34}\equiv1\bmod103$. Its arithmetic marking has exponent three by the [tame ramification criterion](fermat_absolute_shtuka_tame_ramification_joint_exponent_criterion_20261210.md): $103-1$ has 3-part exactly 3, the order of the inertia. The open analytic test is whether there is a trace-one section on this one realized cubic cover; its existence already certifies exact exponent three for the actual algebra, even if the cover does not split as an algebra.

There is an analogous test at every odd $\ell$. Choose a prime $q$ splitting in $\mathbb Q(\mu_\ell,\ell^{1/\ell})$ with nontrivial Frobenius in $\mathbb Q(\mu_{\ell^2})/\mathbb Q(\mu_\ell)$. Chebotarev allows this because the Kummer line over $\mathbb Q(\mu_\ell)$ has cyclotomic-scalar conjugation, while the cyclotomic degree-$\ell$ line has trivial conjugation. Then $\ell$ splits in the cyclic conductor-$q$ degree-$\ell$ field, but $q-1$ has $\ell$-part exactly $\ell$. Thus this field supplies the same arithmetic exponent-three control.

In particular, **if the actual realization factors as a symmetric monoidal functor through restriction to $G_{\mathbb Q_\ell}$, its unrefined algebra necessarily has exact exponent three**: the chosen bad cyclic marking then becomes a product of units, so has an additive retraction. This is a conditional consequence, not a claim that this local factorization holds, or that any specific arithmetic class survives on Habiro. In fact a hypothetical improvement to exponent at most two would rule out this local-only factorization. The trace-one test itself is still open.
