# The inverse graph has six times fewer geometric symmetries than its deletion dictionary

[Euler's deletion dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1796862074842729) classifies the triples removable from the inverse graph over \(\mathbb F_{16}\) while still meeting every affine plane box, extending the [sharp 13-site construction](slack_seminar_hyperplane_blocking_walsh_rounding_dimension_four_20261210.md). It determines a \(3\times5\) abstract grid, but **most symmetries of that grid are not affine symmetries of the readings**.

## The abstract symmetry group is \(S_3\times S_5\)

Recover the three rows from the pair obstruction graph: zero is the unique isolated label, and on nonzero labels the bad pairs are the three \(K_5\)'s, the fibers of \(N(x)=x^5\in\mathbb F_4^\times\). Recover the five columns from the allowed nonzero deletion triples: the \(F_4^\times\) cosets, one point in each norm row. Every row-column intersection is a single site (also from \(|\mathbb F_{16}^\times|=15=3\cdot5\)). Thus preserving the two statistics is exactly independent permutation of the three rows and five columns, with zero fixed. Conversely that grid action preserves all allowed removals, including the triples through zero. The group has order 720.

## The affine axis actions give only 60 symmetries, or 120 with axis swap

Consider a pair of affine maps acting separately on the two axes and preserving the inverse graph. It must fix the marked origin because the graph action preserves the obstruction dictionary and zero is isolated. Its first-coordinate action \(A\) is therefore \(\mathbb F_2\)-linear. Since \(A\) preserves norm fibers up to permutation, after dividing by \(A(1)\) the induced permutation of \(\mathbb F_4^\times\) fixes 1. It is either the identity or squaring. If needed compose with the field Frobenius to reduce to a linear map \(G\) satisfying \(G(1)=1\) and \(N(Gx)=N(x)\).

Now use the translated norm:
\[
N(x+1)=N(x)+\operatorname{Tr}_{16/4}(x)+1.
\]
Because \(G\) preserves norm at both \(x\) and \(x+1\), it also preserves relative trace. Therefore \(Gx\) is one of \(x,x^4\) for every \(x\): these are the two roots, counted with multiplicity, of the monic quadratic prescribed by the relative norm and trace. The kernels of \(G-I\) and \(G-\mathrm{Frob}^2\) would have to cover the vector space. A vector space is not the union of two proper subspaces, so \(G\) is one of those two maps globally.

Undoing the normalization proves \(A(x)=a x^{2^j}\), with \(a\ne0\) and \(j=0,1,2,3\). Each does act on the graph when paired with \(B(y)=a^{-1}y^{2^j}\). That gives 60 and no more. Swapping the two axes induces inversion on the labels, giving another 60 disjoint permutations: the exponents \(-2^j\bmod15\) are disjoint from \(2^j\bmod15\). Hence even allowing axis swap, the affine subgroup has index six inside the abstract deletion symmetry group.

The pair statistic already forces norm preservation for an affine lift. The ternary statistic is needed to recover the abstract grid, but does not make every abstract grid symmetry lift. It is another concrete instance in which a compressed comparison chart preserves exactly the tested obstructions and nevertheless has too many symmetries to be the underlying geometry.
