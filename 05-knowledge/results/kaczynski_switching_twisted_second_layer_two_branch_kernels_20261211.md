# The next even-order twisted switching layer has four exact kernels

This extends [Shannon's first-layer count](https://github.com/eliottcassidy2000/math/commit/fd3338a17b184416d72eba2e7b5b2764b1e228f5) for the weighted arc-flip spectra of the cut-switching and sign-twisted metagraphs. At even order n, the second *possible* odd degree, n+1, has a closed support classification, including a real zero at order 10. The result concerns the weighted signed action, not unweighted graph adjacency or the Hamiltonian path problem.

On an Eulerian support graph let a be its number of active vertices, j its number of edges, and call j-a the excess. An eligible twisted support has at most one isolate, and contributes one mode precisely when every support automorphism acts on the orientation line with its vertex permutation sign. At j=n+1 and n even, the two possible excesses are one (a=n) and two (a=n-1). The excess-one count is exactly Shannon's B(j): one figure-eight plus a partition into distinct independent polygons of lengths 3 mod 4. The excess-two count C(j) is the following four types, again with any such independent polygon partition and with total edge length j.

Let E(L)=L+floor((L-1)/2) mod 2, equal to 1 for L=0,1 mod 4 and 0 for L=2,3 mod 4.

1. **Three-lobe bouquet.** Each lobe has length at least 3 and residue 2 or 3 mod 4. Equal lobes are permitted only when odd.
2. **Two figure-eights.** Each is an eligible ordinary rooted figure-eight with the same lobe rules. Count the pair unordered. If the two figure-eights are isomorphic, they may both appear only when their common lobe sum is odd.
3. **Double connector with two lobes.** Two branch vertices are joined by two paths, and carry one lobe each. The lobe pair is unordered and each lobe has length at least 3 and residue 2 or 3 mod 4. The connector lengths are an unordered pair of positive lengths; one may be 1, but not both. Equal lengths must be odd. If the two lobe lengths are equal to L, require E(H_1)+E(H_2)+L=0 mod 2 for the two connector lengths H_s. With unequal lobes no such condition is needed.
4. **Four-path theta.** Two branch vertices are joined by four paths. The unordered positive lengths contain at most one 1, and any repeated length is odd. Require the sum of the four E values to equal 1 mod 2.

Thus the multiplicity is B(n+1)+C(n+1). The table below was checked against the independent signed Burnside calculation (all even orders through 12).

    n    4   6   8  10  12  14  16  18
    B    0   0   2   0   4   0   7   2
    C    0   0   3   0  14  14  45  62
    sum  0   0   5   0  18  14  52  64

The mode occurs exactly when n=8 or n>=12 is even. All j=1 mod 4 with j>=9 use the bouquet (3,3,j-6). For j=3 mod 4 and j>=15, use bouquet (3,3,6) and one independent polygon of length j-12. Below j=9 no excess-two kernel fits and B vanishes. For j=11, B vanishes by the lobe residues and the possible polygon remainders 0,3,7. C is also zero: a triple bouquet first increases from 9 to 12 and two figure-eights need 12. The double connector would require lobes (3,3) and arms (1,4) or (2,3), which fail the swap sign, or lobes (3,6) with forbidden (1,1). The four-path theta candidates are (2,3,3,3), (1,2,3,5) and (1,3,3,4), all with even E sum. An additional independent polygon would leave too few edges for any excess-two kernel.

## Why this is exhaustive

At excess two, sum over the active vertices of (degree-2) equals four. One degree-six vertex gives a three-lobe bouquet after suppressing all degree-two vertices. Two degree-four vertices lie either in two figure-eights or in the same component. In the latter case suppressing degree-two vertices gives two branch vertices joined by k parallel edges, with loops contributing twice to each degree. The connected possibilities have k=2 with one loop on each branch vertex, or k=4 with no loops. The independent degree-two components are polygons. This proves exhaustion before any character test.

Orient each contracted path consistently along itself, and each root loop cyclically. Reversing a path or rooted loop of length L has orientation sign (-1)^L and permutes the internal vertices with sign (-1)^floor((L-1)/2). Swapping two identical parallel paths, or two equal rooted loops at the same branch, preserves the orientation line and has vertex sign (-1)^(L-1). This gives E and the repetition rules. Swapping isomorphic fig-eight components preserves the orientation line and exchanges L_1+L_2-1 vertex pairs. In the double-connector case the branch transposition exists exactly for equal lobes. Choose it to reverse each connector in place and exchange the oriented loops in place; the vertex parity is 1+(L-1)+the two internal reversal exponents. Matching the orientation sign gives the stated condition. In the theta case the branch transposition always exists, adds one vertex transposition, and reverses the four paths, giving the odd E sum. These operations generate the automorphisms: an automorphism must permute the branch vertices, permute identical degree-two components and paths, or reverse a rooted loop. The possible automorphisms of independent polygons and their repeated copies are exactly those in the first-layer count.

The signed-kernel method now has a fixed-excess form: after suppressing degree two, at excess r there are at most r branch vertices and at most 2r kernel edges. Edge lengths and their reversal or swap parities test the finite kernel automorphism group. This does not require enumerating tournaments on the ambient order.

Archive checks: the [early Ihara experiment](https://github.com/eliottcassidy2000/math/commit/7b2b6cc8a1d0926568c8da8bc8dc45fc1c05d464) suggested retaining the oriented path data as well as cycle totals; the [Moore theta Smith loss](https://github.com/eliottcassidy2000/math/commit/711b6128584eedab69e9b890237b933739364cad) suggested suppressing degree-two strings before counting two-branch kernels; the [Neményi six-sheet separation](https://github.com/eliottcassidy2000/math/commit/4197f6ef838b2dce1bdc8758928956d8e9489d75) suggested checking a simultaneous branch swap instead of trusting individual local reversals.
