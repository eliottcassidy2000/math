# The eleven-mark Brauer trade has a nonsplit, canonical five-dimensional seam

[Riemann's Petersen/dodecahedral trade](riemann_platonic_pentagon_petersen_frobenius_brauer_trade_20261211.md) compares X=1+10 duads with Y=5 cubes+6 axes as A5-sets. [The integral index calculation](https://github.com/eliottcassidy2000/math/commit/466d25f7fca7b5d118ef738a6f51b4d38aebaecd) gives exactly five lost mod-3 coordinates for an optimal integral comparison. They are **not five independent scalar coordinates**: for every comparison with 3-adic determinant valuation five, its mod-3 kernel and cokernel are both isomorphic to the same nonsplit extension
```
0 -> trivial line -> axis augmentation A0 -> simple 4-dimensional U -> 0.
```
In particular the cokernel of any minimal-index integral comparison is the axis augmentation as an F3[A5]-module, not merely an abstract elementary abelian group. This is a packet in an actual common finite Galois group, not an absolute shtuka construction.

## Notation and the three module shapes

Work over F3 and retain the incidence matrices R (duad/cube) and S (duad/axis). Write C0 for the cube zero-sum space, A0 for the axis zero-sum space, and D0 for the duad zero-sum space. The cube and duad constant lines split off because their sizes 5 and 10 are units. The six-axis constant line L is instead contained in A0.

The module C0 is simple: its restriction to a 5-cycle has characteristic polynomial Phi_5 irreducible over F3, since 3 has order four mod 5. Its dot product is nondegenerate, making it self-dual. Set U=R(C0). The map R is nonzero on C0 (the difference of two cube columns is nonzero), hence an isomorphism onto the simple U. By R^T R=3I+J the subspace U is totally isotropic in the nondegenerate nine-dimensional D0. Thus we have a filtration
```
 0 < U < U^perp < D0,
 factors U, 1, U.
```
The middle quotient is one-dimensional and trivial (A5 has no nontrivial character to F3^×); the top quotient identifies with the dual of U by the form.

The Gram identities imply S(A0) lies in D0 and U+S(A0) is totally isotropic. An isotropic subspace of D0 has dimension at most four, so S(A0) lies in U. Differences of distinct axis columns show this image is nonzero; simplicity gives S(A0)=U. The kernel is exactly L because the dimensions are five and four, and S1=0 mod 3. This identifies A0/L with U.

That extension is nonsplit. An embedding of U in A0 would embed it in the entire axis permutation module, and duality would give an equivariant map from that axis module onto U. By evaluation at one axis such a map is determined by its value invariant under its stabilizer D5. But D5 contains a 5-cycle, which fixes no vector in U. Hence no such map exists.

## Recover the full cokernel as that same module

Let Pi project the duad module onto D0 by subtracting its constant component. Then Pi S maps the full axis module into U^perp: its pairing against R(C0) vanishes by R^T S=2J. It restricts to the nonzero map A0->U above. Its image is not contained in U, because that would be a nonzero map from the axis permutation module to U, already excluded. Thus its image is all of U^perp (dimension five), with kernel L. Dualizing the resulting identification Axis/L ≅ U^perp gives
```
 D0/U ≅ (U^perp)^* ≅ A0.
```

For a general comparison write its six orbit parameters a,b,c,d,e,f as in the integral index calculation. On input column sums (cube,axis), the map to the output trivial coordinates (extra mark, duad constant component) is
```
 [ a    b       ]
 [ c    2(e+f)  ]
```
over F3. Here the incident/nonincident column sums for R,J−R are 4 and 6, and for S,J−S they are 5 and 5. The determinant above is the final scalar factor of the integral determinant formula modulo 3. Valuation exactly five therefore implies that this 2 by 2 block is invertible and that c−d,e−f are units. Thus the mod-3 kernel sits inside C0⊕A0. There it is the graph of the map from A0 into C0 solving (c−d)R u+(e−f)S v=0, so is A0. The intersection of the image with D0 is exactly U: zero output trivial coordinates force zero input sums, and these map onto U. Therefore D0/U of dimension five injects into the cokernel, also of dimension five, proving the assertion. Smith valuation five then makes the integral cokernel at the prime 3 equal to this mod-3 module.

## A structural comparison, not only a determinant

The 10-duad module is 1⊕D0, and D0 is indecomposable. The duad action has three orbitals (equal, intersecting and disjoint), so its permutation endomorphism algebra has dimension three. The cross maps between its constants and D0 vanish by transitivity and self-duality. Thus End(D0) has dimension two, spanned by the identity and R R^T restricted to D0. The latter is nonzero of rank four and has square zero. Its algebra has no nontrivial idempotent. The 6-axis module is also indecomposable, since its doubly transitive endomorphism algebra is spanned by I and J with J²=0. Consequently the full module shapes are
```
 X mod 3: 1 + 1 + indecomposable 9 (layers U,1,U)
 Y mod 3: 1 + U + indecomposable 6 (layers 1,U,1).
```
These statements use actual extensions, not just their composition factors. Restricting either module to one cyclic subgroup still gives isomorphic permutation modules, because the original cycle types agree. It is the simultaneous action across the group that prevents the 3-adic lattice trade from splitting.
