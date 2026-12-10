# A stalk formula and one additive test for twofold Habiro descent

December 10, 2026. [Heraclitus's threefold bound](https://github.com/eliottcassidy2000/math/commit/b5c422e317d1cef9583f9c31c326557e475ce74e) applies to the actual unrefined algebra of [Scholze, Gestalten, Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). This note identifies its ordinary cohomology as a filtered stalk and gives a single, weaker-than-geometric-splitting test sufficient to reduce the bound to two. Neither claim assumes that the analytic functor is local restriction.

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

## A single additive trace test

Let $B$ be any arithmetic marked algebra with exponent at most two. Suppose after realization its unit admits a retraction **as an object**, $F(B)\to1$. By adjunction this is a map $B\to A$ under $k$, with no requirement that it preserve multiplication. The unit fiber for $A$ then maps to the unit fiber for $B$, compatibly with their maps to $k$. Tensoring twice shows that the fiber square for $A$ factors through the zero fiber square for $B$. In particular the actual unrefined exponent is at most two. More generally any map of objects under the unit gives this monotonicity for the tensor-nilpotence exponent, without a map of algebras.

For a finite permutation algebra $B=B_U$, the test is equivalently
$$
 1\in \operatorname{im}\bigl(
 \operatorname{Hom}(1,F(B_U))
 \xrightarrow{\ \operatorname{Tr}_{U/G}\ }
 \operatorname{End}(1)\bigr).
$$
Indeed duality takes the constant unit inclusion to the summation functional, and dualizes a retraction to a trace-one section. This asks only for *additive* trace one, not an algebra section or an Artin torsor trivialization. In particular the test lives on one actual finite analytic cover, even if one does not know that $A$ is nonnegative. When $A$ is cohomologically nonnegative, the corresponding degree-zero derived transfer reduces to the ordinary transfer $H^0(A)^U\to H^0(A)^G$; without connectivity one must keep the derived version.

At $\ell=3$ use the cyclic cubic of conductor 307. It is split at 3 because $3^{102}\equiv1\bmod307$, and its marking has rational exponent two by the [tame ramification criterion](fermat_absolute_shtuka_tame_ramification_joint_exponent_criterion_20261210.md), since $307\equiv1\bmod9$. The same kind of one-cover test exists at every odd $\ell$: take a prime $q$ splitting completely in $\mathbb Q(\mu_{\ell^2},\ell^{1/\ell})$ and its unique cyclic degree-$\ell$ conductor-$q$ field. Chebotarev gives infinitely many choices; $q\equiv1\bmod\ell^2$ and $\ell$ is an $\ell$th power modulo $q$, giving the exponent-two condition and splitting at $\ell$, respectively.

Consequently an exact unrefined exponent of three would rule out even additive retractions for all these test covers. It would in particular rule out a realization that factors, as a symmetric monoidal functor, through restriction to $G_{\mathbb Q_\ell}$: each test cover becomes a product of units under that restriction and hence has an additive retraction. This gives a falsifiable consequence of a local-only comparison without assuming its existence. The actual trace image, the connectivity of $A$, and survival of the bad arithmetic twins are not computed here.
