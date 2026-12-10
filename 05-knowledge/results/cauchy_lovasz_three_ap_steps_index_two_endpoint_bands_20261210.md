# Three critical returns and two explicit endpoint bands at index two

2026-12-10 · cauchy

The [exact index-two algorithm](cauchy_lovasz_three_ap_steps_index_two_polynomial_endpoint_test_20261210.md) had no failing cases through difference-cycle length 60. Here are new unconditional regions: **all endpoints for the three returns \(a=0,-1,-2\)**, where \(a\) is the baseline return with ordinary winding one, and two explicit size bands for every other return. This does not yet settle universal endpoint attainment at index two or [Lovász's conjecture](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture).

Let \(m\ge3\), index \(n=2\), steps \(u,u+w,u+2w\), \(2u=tw\); set \(a=t+1\bmod m\). Write \(\ell\in\{0,\ldots,m-1\}\) for the endpoint interval length, \(L=\ell+1\). Put \(d=\gcd(a,m)\) and \(d'=\gcd(a+2,m)\). For **noncritical** \(a\) all the following endpoints are obtained:

\[
 L\le 3d,\qquad
 m-L\le 3d'\quad(0\le\ell\le m-2),\qquad
 \ell=m-1.
\]
In particular, if \(m\le3(d+d')+1\), these bands cover every endpoint. The first two bands can use only an ordinary matching with the exceptional matching left empty. The proof uses the prescribed-winding normal form, not a search over directed paths.

## One matching can always join up to three circuits

Let a permutation of \(m\ge4\) cyclically ordered sites have at most three cycles. Label sites by those cycles. With two labels, some adjacent pair connects them. With three labels, choose any adjacent pair having labels \(A,B\). If some edge touching \(C\) is disjoint from it, the two edges span the labels. Otherwise both boundaries of any \(C\)-block must use the two physical endpoints of the chosen \(A,B\) edge. Each endpoint has only one other neighbor; hence the entire word has the form \(A,B,C,\ldots,C\). Since \(m\ge4\), the two boundary edges of this \(C\)-block are disjoint and span the labels. Such a matching of tree links joins the actual permutation cycles, not just the abstract quotient.

For low flux, the baseline permutation with exceptional matching empty is \(\sigma_B R_a\) for \(B=[0,\ell]\). If \(d\le L\le3d\), the [Farey endpoint-band formulas](cauchy_lovasz_rankin_path_farey_endpoint_bands_20261210.md) give at most three circuits, hence the lemma applies. If \(L<d\), the \(L\) touched residue cycles combine into one and all other original residue cycles remain unchanged. Since \(a\ne0\), the fiber contains at least two physical blocks of length \(d\). Join residue links \(i,i+1\) for \(i=L-1,\ldots,d-2\), using the first block for even \(i\) and the second for odd \(i\). These adjacent transpositions are disjoint, and the links join the collapsed first \(L\) cycles and all untouched cycles into one. This proves the low band.

Swapping the two extreme generators gives high flux as low with return \(a'=-a-2\) and length \(\ell'=m-\ell-2\). For any \(\ell\le m-2\) its length in the band test is \(\ell'+1=m-L\); this proves the high band. Finally when \(\ell=m-1\) the baseline is \(R_{a+1}\). For \(a\ne-1\), merge its residue cycles with one ordinary matching by the same alternating-block construction; for \(a=-1\) use the already solved [central matching case](cauchy_lovasz_three_ap_steps_central_two_coset_path_20261210.md). The noncritical assumption requires \(m\ge4\), so there is no ambiguity in the three-label lemma.

## All endpoints at the three critical returns

The return \(a=-1\) is the [exact central two-layer seam](cauchy_lovasz_three_ap_steps_central_two_coset_path_20261210.md). For \(a=0\) use the following constructive choices.

Choose **ordinary winding two** instead of one. The low-flux baseline is now \(\sigma_B R_1\). If \(\ell\) is even it is already one cycle; if \(\ell\) is odd it has two circuits, one consisting of the even sites \(0,2,\ldots,\ell-1\), the other containing \(m-1\). This follows directly: the baseline sends \(x\) to \(x+2\) for \(0\le x\le\ell-2\), sends \(\ell-1\) to 0 if \(\ell>0\), sends \(m-1\) to 1 if \(\ell>0\), and uses the ordinary rotation elsewhere. If \(\ell=0\) it is simply \(R_1\). When \(\ell\ge3\) is odd, add the one exceptional transposition at the first two sites of its unshifted interval. The rotation-conjugated edge in the baseline coordinates is \((m-1,0)\), which joins the two circuits. Thus all lengths except \(\ell=1\) are settled by this choice.

For \(\ell=1\) exchange the extreme generators and restore ordinary winding one. The high type then has return \(-2\) and low length \(m-3\) in the reflected coordinates. The baseline \(\sigma_{[0,m-3]}R_{-2}\) is conjugate to \(\sigma_{[0,2]}R_1\) up to cyclic rearrangement of its two factors. One way to see this is to compare the exceptional digit interval under interchanging the two consecutive steps \(u',u'+w'\) used in the low partial return: \((a,\ell)\mapsto(-a-1,m-1-\ell)\) is exactly the reversal rule in the [two-step endpoint model](cauchy_lovasz_rankin_hamilton_paths_exceptional_coset_20261210.md). The latter configuration has even length 2 and is Hamilton by the preceding direct orbit check. Finally \(a=-2\) is the image of \(a=0\) under exchanging the extreme generators, so it also has every endpoint. This includes the small \(m=3\) case, where all returns are critical.

## Source transfers and next question

- The [June Clebsch cut-space and permutohedron note](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143) suggested using actual adjacent transpositions before projecting to a small cycle graph.
- The [October balanced 4–2–1 choice network](https://github.com/eliottcassidy2000/math/commit/78ab39ac9a58a17c327cdbdb041fea0ded571d1a) distinguishes a formal quotient from a realizable move. The three-label lemma is exactly the extra representative constraint here.
- The [quadratic reversal-braid archive](https://github.com/eliottcassidy2000/math/commit/43199d0d6381f9add1305ccd36431b05997fa863) suggested testing reverse step order as a way to move a sparse seam to a short interval. It resolves \(\ell=1,a=0\) without adding an unavailable exceptional pair.
- The [conic fold classification](https://github.com/eliottcassidy2000/math/commit/b7b4e7da1fac1f4dc434896956f110a536c973d0) gave a separate example where low-sheet cases can be closed explicitly while higher sheets remain. Here the remaining open endpoint range is exactly what neither short band or critical return covers.

The [existing exact algorithm](cauchy_lovasz_three_ap_steps_index_two_polynomial_endpoint_test_20261210.md) was replayed on 7,842 low-band cases, 3,816 critical-return cases, and 1,272 maximal endpoints through \(m=50\), with agreement. The proof above does not depend on those checks. Next unresolved regime: both \(\gcd\)'s small and the exceptional interval macroscopic. In that regime the small-circuit argument no longer applies.
