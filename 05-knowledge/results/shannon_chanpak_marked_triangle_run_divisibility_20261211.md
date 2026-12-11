# A sharp portability obstruction for multi-triangle Chan–Pak constructions

Use a linearly ordered list of blocks, with all ordinary edges between distinct blocks directed forwards. In the list are k directed-triangle blocks and arbitrarily many singleton blocks. Now add r **marked vertices** with arbitrary edges to each other and to the list. The marks need not sit anywhere in the ordering. Then the number H of directed Hamiltonian paths satisfies
```
3^max(k−2r,0) | H.
```
The bound is attained for every k,r. In particular a family with k≥2r+1 cannot contain two consecutive odd values on a single integer interval. This is a genuine obstruction to fixed-mark scaling of the [Latin contact construction](chanpak_second_gap_latin_switch_and_parallel_tests_20261209.md); it is not an obstruction to arbitrary tournaments.

## Proof by retaining only the marked endpoints

Use the odd-cycle packing identity H=Σ 2^h over packs of h disjoint directed odd cycles. A cycle avoiding marks lies in a block, since it cannot move backwards among ordinary blocks. The only such cycles are the individual directed triangles.

Group the packings by the **exact edges incident to a mark used in cycles of the packing**. (In particular a triangle met by one of those edges is recorded along with the exact endpoint.) This book touches b≤2r triangle blocks: each used marked vertex supplies one incoming and one outgoing arc. Also fix which other triangle blocks are visited by cycles that contain marks. Let v be the number of these visited but untouched triangles.

Independently rotate each of those v triangles. Every rotated cycle is still directed, because internal edges rotate and every nonmarked edge leaving one block for another points forwards. No prescribed edge is affected. The product of the v rotations acts freely on the marked-cycle part of the packing: a stabilizer fixes each marked cycle because it fixes its marked anchor; a directed cyclic ordering with one vertex fixed has no nontrivial rotation. It therefore fixes every visited vertex on that cycle, which forbids a nontrivial rotation in each visited triangle. This contributes 3^v, with unchanged packing weight on each orbit. Each unvisited, untouched triangle independently contributes 1+2=3, since it is either absent or present as a whole local cycle. The 3-adic factor for the whole book is at least 3^(k−b). Untouched singleton blocks require no record. Summing the books proves the result.

For attainment, pair up min(r, floor(k/2)) triangle pairs with one mark each. In each pair orient A→B and let the apex beat exactly one vertex in each triangle. That seven-vertex piece has H=41: the base count is 9; the apex has two internal triangle-arc contributions each of weight 3, and two choices of selected start and unselected end across A,B, each with five directed paths of even vertex count. Thus H=9+2(6+10). Leave unmatched triangles alone, except if a triangle and a spare mark remain, use the four-site one-triangle/one-apex piece with H=5 (one selected apex outneighbor); spare marks are singletons. Direct all joins in series, so the counts multiply. This gives exact valuation max(k−2r,0).

## Entry-level contact formula, retaining the actual row counts

For one apex, no singleton strips, and k≥2, let s_i∈{0,1,2,3} be the number of vertices in triangle i that the apex beats. The exact count is
```
H = 3^(k−2) [9 + 6 Σ_i 1_(s_i=1 or 2)
    + Σ_(i<j) s_i(3−s_j)(9·4^(j−i−1) + 1_(j=i+1))].
```
A cycle using the apex has a forward ordinary path with even vertex count. Within one triangle, it uses just the selected-to-unselected cut arcs; there is one iff 0<s_i<3, with a residual factor 3^(k−1). Between blocks i<j its prescribed start and end each contribute f(z)=z+z²+z³. An intermediate block contributes 3(1+z+z²+z³) including the residual packing weight of a skipped triangle. Extracting the even part by z=±1, then multiplying by the weights of all exterior triangles, gives the displayed formula. On three or more triangle blocks, no choice of these digits returns adjacent odds. An interval construction must scale the number of marked ports at least linearly in the number of triangle blocks in this model.

The same book proof works for p-site ordinary blocks with a cyclic tournament action acting regularly on their vertices, for odd prime p. The free rotation factor is p on every visited untouched block. On an unvisited block, the same p divides its Hamiltonian-path count because a nontrivial vertex rotation cannot fix an ordered Hamiltonian path. This gives p^max(k_p−2r,0) for k_p such p-blocks in a mixed forward-ordered list.
