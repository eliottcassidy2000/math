# Exact projective p-colour width: ternary exceptional cutoffs and the sixth-root seam

The [marked odd-prime Witt width](./p-colored-tournament-evaluation-odd-witt-rank-and-scale-seam.md) permitted projective aliases whenever λ²−λ+1=0. We can now completely remove that ambiguity in the width problem, requiring pairwise distinct projective points AND pairwise distinct projective hyperplanes. Here the colour sum condition is still on chosen lifts, not independent of scaling.

**Theorem.** For p≡5 mod6 the marked width already equals the projective width. For p≡1 mod6, the projective width is one at n=1 and agrees with the marked width at every n≥2. For p=3, the first four projective widths are **1,2,4,7**, rather than the marked widths 2,3,5,8, and every n≥5 agrees with the marked formula.

## Uniform no-alias existence by isotropic incidence

Let M be uniformly chosen among rank-minimal p-colour evaluation matrices of size m. Both its right and left kernels are maximal totally isotropic subspaces, dimension w. Let the symmetric form I+J have radical dimension r=0 or1, quotient dimension d=m−r, and Z singular vectors including zero. A projective coincidence forces a line span(e_j−λe_i) inside one kernel, where λ²−λ+1=0. For m≥3 these collision lines are nonradical.

The isometry group of I+J acts by M↦gᵀMg, permuting the rank-minimal matrices and transitively acting on nonradical singular lines. For this last assertion, in the nondegenerate quotient extend a singular line to a hyperbolic plane by a companion vector, then identify its orthogonal complement by the dimension/discriminant classification. Radical components of a line may be changed by a linear shear into the radical. Thus every nonradical singular line has the same incidence probability in either kernel. Counting incidences gives exactly
[
 \Pr(\ell\subset\ker M)=\frac{p^w-p^r}{Z-p^r}.
]
The same formula holds for the left kernel. In the quotient this is 1/(p^k+1) when d=2k+1 or d=2k nonsplit, and 1/(p^{k-1}+1) when d=2k split. These are the elementary isotropic point counts: splitting off a hyperbolic plane gives the recursion Z_d=(p−1)p^{d−2}+p Z_{d−2}, starting at dimension 0,1 or an anisotropic plane.

There are t*binom(m,2) forbidden collision lines, with t=1 at p=3 and t=2 at p≡1 mod6. The union bound over the right and left kernels is strictly less than one whenever
[
 t m(m-1)<p^{\lfloor(m-2)/2\rfloor}+1.
]
Using the exact quotient formula sharpens this for small m. It proves existence for every m≥12 at p=3, every m≥8 at p=7, and every m≥6 at p≥13 with collisions possible (check the first two values, then advance by two). At p=3 it also proves m=9; at p=7 it proves m=4,5,7; at p≥13 it proves m=3,5 and m=4 except p=19. The residual finite existence cases m=6,7,10,11 at p=3, m=6 at p=7, and m=4 at p=19 have the explicit matrices supplied below.

## Why the ternary failures really occur

At p=3 the collision lines are exactly span(e_i+e_j). Any two distinct such lines have symmetric pairing 1 or 2 mod3 (according to whether their supports are disjoint or intersect). Hence a totally isotropic kernel contains at most one of them.

- m=2: the one collision line is the radical and rank minimum one is impossible without a collision.
- m=3: the four singular lines consist of the three forbidden lines and one clean line. Any rank-minimal matrix has distinct nonzero right and left kernels because the symmetric part is nondegenerate. Both cannot choose the only clean line.
- m=5: the radical quotient is the nonsplit four-dimensional form with ten singular lines. There are exactly ten collision lines in the original space, and each maximal kernel contains an expected 10/10=1 collision lines. Since at most one is possible, **every** maximal kernel contains one.
- m=8: the radical quotient is the seven-dimensional form. The incidence probability for each collision line is 1/(3³+1)=1/28. There are 28 lines. Again **every** maximum kernel contains exactly one. An independent subspace census gives 1120 maximum kernels, all with exactly one collision, confirming the incidence argument without relying on a random search.

Thus the marked maxima m=2,3,5,8 fail at n=1,2,3,4. Clean width one is immediate; clean width two at rank two and width four at rank three follow from the small exact census; clean width seven at rank four follows from the explicit witness below. In higher dimensions the rank-minimal witnesses and union bound achieve the marked maxima. At odd p≡1 mod6, n=1 must have only one projective point; all higher optimal widths are covered by the bound or witnesses. The p≡5 mod6 case has no collision lines at all.

## Exact finite witnesses and census

Each row below lists p, m, rank, M, with pair sums one, diagonal one and every row/column nonproportional to any different row/column:
```json
[[3,6,4,[[1,0,1,1,1,1],[1,1,1,1,2,1],[0,0,1,1,2,2],[0,0,0,1,1,0],[0,2,2,0,1,1],[0,0,2,1,0,1]]],[3,7,4,[[1,2,0,1,1,1,2],[2,1,0,0,1,0,0],[1,1,1,0,2,2,0],[0,1,1,1,2,1,1],[0,0,2,2,1,1,0],[0,1,2,0,0,1,0],[2,1,1,0,1,1,1]]],[3,10,5,[[1,2,1,0,2,0,1,1,2,1],[2,1,0,1,2,1,0,2,2,2],[0,1,1,1,1,2,0,2,1,1],[1,0,0,1,1,2,0,0,2,0],[2,2,0,0,1,2,1,2,2,1],[1,0,2,2,2,1,1,1,1,1],[0,1,1,1,0,0,1,0,0,1],[0,2,2,1,2,0,1,1,0,0],[2,2,0,2,2,0,1,1,1,2],[0,2,0,1,0,0,0,1,2,1]]],[3,11,5,[[1,1,0,1,2,0,1,2,1,2,1],[0,1,0,0,0,2,2,2,1,0,1],[1,1,1,1,0,2,2,1,0,2,1],[0,1,0,1,0,1,1,0,0,1,1],[2,1,1,1,1,0,0,1,1,2,2],[1,2,2,0,1,1,0,1,1,1,2],[0,2,2,0,1,1,1,0,0,2,0],[2,2,0,1,0,0,1,1,0,2,0],[0,0,1,1,0,0,1,1,1,0,1],[2,1,2,0,2,0,2,2,1,1,2],[0,0,0,0,2,2,1,1,0,2,1]]],[7,6,3,[[1,3,0,6,4,0],[5,1,3,1,5,6],[1,5,1,6,3,5],[2,0,2,1,0,2],[4,3,5,1,1,0],[1,2,3,6,1,1]]],[19,4,2,[[1,5,14,2],[15,1,17,9],[6,3,1,1],[18,11,0,1]]]]
```
For p=7,m=3 the exhaustive census below gives exactly two clean rank-two matrices; for p=3,m=4 it gives 36 clean rank-three matrices. The counts at m≤5 for p=3 and m≤4 for p=7 are grouped by "rank:clean":
```json
[[3,1,{"1:1":1}],[3,2,{"2:1":2,"1:0":1}],[3,3,{"3:1":15,"2:0":12}],[3,4,{"4:1":459,"3:0":234,"3:1":36}],[3,5,{"5:1":37260,"4:0":11880,"4:1":9639,"3:0":270}],[7,1,{"1:1":1}],[7,2,{"2:1":5,"1:0":2}],[7,3,{"3:1":287,"2:0":54,"2:1":2}],[7,4,{"4:1":100499,"3:0":7308,"3:1":9842}]]
```

This gives an exact small ternary exception pattern 1,2,4,7 rather than the unmarked 2,3,5,8. The eighth ternary register necessarily carries a proportional pair in *every* optimal kernel, even though there are 1120 possible kernels. It is a concrete example of local marks that are individually movable but whose aggregate defect cannot vanish. The six-order scale roots, the octad Witt count, and the fixed-mark gluing principle are all visible in this one result. No global arithmetic height bound is inferred.
