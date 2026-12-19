# The Moore ladder through Koizumi’s signed domino transfer

Source: Junnosuke Koizumi, “Signed domino tilings and the ADE classification,” [Hexagon 2612.03977v1](https://hexagonmath.org/pdf/2612.03977v1), Proposition 2.1. Use the attached Hexagon version, not the unrelated publication with the same arXiv number.

Given a simple graph H with adjacency A (not necessarily bipartite), take its bipartite double cover B(H) with adjacency [[0,A],[A,0]]. On 2t layers, the reference-vertical signed count satisfies
```
Z_B(H)(n) = (−1)^(t N) det u_n(A),  n=2t+1,  N=|V(H)|,
u_n(x)=U_(n−1)(x/2).
```
Indeed B(H) has the ± adjacency spectrum of H, and Koizumi's signed formula is the product of det(x_j² I−A²) over the positive eigenvalues x_j of the layer path. Taking out the explicit signs gives det u_n(A). This is a signed matching count with a legally defined bipartite graph, even when H contains odd cycles. Compared with the archive's one-eighth quadratic-reciprocity wedge, the signs are read from alternating matching cycles, not borrowed from a planar rotation; compared with tournament tilings, the fixed vertical matching plays the role of the marked Hamilton spine. The last comparison is a dictionary for marks, not an identification of the counts.

Apply this to the diameter-two Moore ladder using A²+A−(d−1)I=J. On the all-ones direction A reads d, on its complement A has the roots of x²+x−(d−1), and their multiplicities follow from trace zero. This produces the following exact signed formulas at every odd height, writing t=(n−1)/2.

- Degree 2, H=C5: Z=(-1)^t n·1_(5∤n). The two nonprincipal eigenvalues are 2cos(2π/5) and 2cos(4π/5), both with multiplicity two. If 5∤n, their u_n factors multiply to ±1 because multiplication by n permutes the nonzero residues mod 5 up to reflection. Otherwise both vanish.
- Degree 3, H=Petersen: Z=u_n(3)n⁴ · (u_n(1))⁵. The spectrum is 3¹,1⁵,(−2)⁴. The last factor is 1,0,−1 for n≡1,3,5 mod 6. Thus there is an exact missing 3-phase and an n⁴ factor on the surviving heights.
- Degree 7: Z=u_n(7)u_n(3)²¹n²⁸, with no missing odd heights, from 7¹,2²⁸,(−3)²¹.
- Degree 57, conditional: Z=u_n(57)u_n(7)¹⁷²⁹u_n(8)¹⁵²⁰. There are no missing odd heights and no polynomial factor from eigenvalue 2. The multiplicities sum to 3250 and are forced by the Moore equations, so this invariant cannot distinguish two candidate degree-57 graphs with those equations.

The degree-two to degree-three jump is exact: from linear growth on allowed heights to exponential growth with an n⁴ factor, and from missing 5-divisible heights to missing 3-divisible heights. Degree seven eliminates the zero phase; degree 57 would eliminate the spectral-edge factor. This sharpens the attachment's general spectral classification along the user's named Moore ladder, but it is not an existence test for degree 57. The useful next distinction for that problem is a nonuniform horizontal mark that breaks the automatic equality of adjacency spectra, in the same spirit as the paired seam and named tournament port.
