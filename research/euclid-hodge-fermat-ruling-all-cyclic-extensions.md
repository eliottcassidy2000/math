# Every finite abelian extension with cyclic quotient is a Fermat ruling extension

The [single ruling's parity cochain](https://github.com/eliottcassidy2000/math/blob/aa497229bf40df4ca7905397405e67a73572db94/research/littlewood-fermat-ruling-saturation-nonsplit-parity-extension.md) can encode *arbitrary integral top cohomology*, not only one projective-plane bit. Consequently every finite abelian extension
```
0 → T → E → Z/g → 0
```
is realized, as a marked extension, by starting with sparse same-matching planes and H on a complex even-degree Fermat fourfold, then adjoining one pulled-back quadric ruling A. The old and new saturation quotients are T and E. The difference D of the two rulings instead gives extension class 2t modulo 2gT, where t is the chosen sign convention for the class of A modulo gT. These constructions do not identify any unknown class on the pinned sextic.

## Parity implementation lemma

Let X be a finite 2-dimensional simplicial complex and let an integral simplicial 2-cochain c on it be specified, with an orientation on each triangle. There is a subdivision Y of X, followed by barycentric three-coloring, and a binary parity assigned to its vertices such that the indicator of all-even triangles represents c in H²(Y;Z)=H²(X;Z).

For each original triangle σ with c(σ)≠0 put |c(σ)| mutually disjoint small closed triangles strictly inside σ. Triangulate the region around them and use the same old boundary on every original triangle. Barycentrically subdivide, so the three parts are vertices, edges and triangles of the refined complex. For each chosen small triangle choose one of its six barycentric flags whose part-order orientation has sign sign(c(σ)) relative to σ. Three flags have either sign. Give even parity to the three vertices of each chosen flag and odd parity to all others. The only even face-centers are the chosen interior triangles, and within each such triangle only one vertex and one edge are even: the small triangles have disjoint closed supports. Therefore the chosen flags are *exactly* the all-even top faces. The cochain evaluates to c(σ) on the oriented subdivided chain for σ. Pullback along the simplicial subdivision chain map identifies the cohomology class, including its torsion component.

Choose distinct Fermat phase labels of each required parity in each part, padding to a common even degree. Leave precisely the top faces of Y unmarked. The unused ridges give zero additional relations, so the partite-complement presentation is H²(Y;Z). On this presentation the pullback ruling is exactly the all-even indicator. Thus the construction realizes the pair (H²(X;Z),[c]) as the full plane quotient with its named ruling.

## Classification and realization

Choose X to have H²(X;Z)=Z⊕T: for instance take a 2-sphere and disjoint degree-m Moore complexes for the cyclic factors of T, triangulated via mapping cylinders. In any abelian extension as above, choose a lift x of 1∈Z/g so that gx=−t∈T. It is presented by E=(Z⊕T)/<(g,t)>. Represent (g,t) by an integral 2-cochain and apply the lemma. Since g is nonzero, T embeds in the new finite quotient and this is precisely the given marked extension, not just an isomorphism type. The difference relation D=2A−m²H at degree 2m imposes (2g,2t) instead.

In particular adjoining the difference need not erase a nonsplit gluing. The map T/gT → T/2gT taking t↦2t kills the extension class exactly when 2t∈2gT. For a concrete surviving example take T=C₃, g=3 and t a generator. The ruling gives C₉ and the ruling difference gives C₁₈; the split comparison gives C₃² and C₆×C₃. Thus the projective-plane example's disappearance is particular to order-two torsion.