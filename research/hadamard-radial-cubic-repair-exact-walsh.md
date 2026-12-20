# Cubic radial repair costs exactly 560

The pinned F32 radial repair staircase now reads 740 (additive), 620 (quadratic), **560 (cubic)**, 510 (quartic), 500 (quintic). These are minimum whole-label edit counts with Frobenius and both marked translations imposed, minimizing also over the 480 admissible radial palettes. Degree means Boolean degree of the correction on the eight-bit quotient, not field-polynomial degree.

## Exact cubic census

| Unrestricted optimum | Cubic optimum | Palettes |
|---:|---:|---:|
| 500 | 560 | 12 |
| 500 | 570 | 66 |
| 500 | 580 | 198 |
| 500 | 590 | 84 |
| 510 | 570 | 6 |
| 510 | 580 | 30 |
| 510 | 590 | 70 |
| 510 | 600 | 14 |

## Matching upper and lower certificate

Build the independent pinned cubic monomial basis by averaging over the five Frobenius powers and eliminating, as in the [degree-threshold note](https://github.com/eliottcassidy2000/math/blob/0f58cc7389135099ba721c0719dd6e09f898bfe7/research/hadamard-radial-nearest-repair-exact-boolean-degree.md). It has dimension 16. Each of the 51 nonorigin quotient orbits has a 16-bit evaluation signature s. On its representative square, each raw corner contributes a label y=P(x+d)+d+Tr(x), where the last trace is on the representative x, not on the shifted point. For character k=1,2,3 deposit (-1)^(k·y) at s in the kth array and take its Walsh transform W_k. This omits the origin orbit, whose four matches are forced; each other orbit has length five.

For correction masks a,b the score is S=W_1(a)+W_2(b)+W_3(a XOR b). The edit count is 1020−5(204+S)/4. To maximize S exactly, any two channels may be the loop variables, as all three masks XOR to zero. Sort the chosen two tables into value buckets u,v; let M be the maximum of the third table. Enumerate in decreasing order, and evaluate pairs only when u+v+M exceeds the best actual score already seen. The bound excludes the full Cartesian block whenever that inequality fails. Seed using the pairs of maximum buckets from each two-channel choice. Only 265,374 interior candidate pairs were evaluated, apart from the seed pairs, across the 480 palettes. There is no heuristic stopping criterion.

Explicit correction witnesses use the field and orbit order of the [previous note](https://github.com/eliottcassidy2000/math/blob/0f58cc7389135099ba721c0719dd6e09f898bfe7/research/hadamard-radial-nearest-repair-exact-boolean-degree.md):
- Unrestricted:cubic 500:560, palette `222310`, correction `0000032210130030203212232202332012101112002111302221`.
- Unrestricted:cubic 500:570, palette `131210`, correction `0000131332321023310202203120021302201112303311120300`.
- Unrestricted:cubic 500:580, palette `321110`, correction `0022231201031030011212033333323213023003023120201212`.
- Unrestricted:cubic 500:590, palette `312110`, correction `0202231201033100313331301330311213121312300200100122`.
- Unrestricted:cubic 510:570, palette `132000`, correction `0000131322220022311302203131131302201012303201030301`.
- Unrestricted:cubic 510:580, palette `123000`, correction `0000123210300323230301103021122123101010212101011212`.
- Unrestricted:cubic 510:590, palette `231000`, correction `0000202312113022021002233101101301132311333202300302`.
- Unrestricted:cubic 510:600, palette `321000`, correction `0022301010120103032323103021302101321030032323211210`.
All eight corrections were expanded to their 256-entry truth tables to check the cubic degree by the subset Möbius transform, and the edits were separately recounted directly on the squares.

Connects [Euclid's quadratic Walsh calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4b0dbd93008f77c69ab552d1e56a8fa778fb675b/research/euclid-project11-radial-quadratic-repair-census.md) with the [quartic syndrome calculation](https://github.com/eliottcassidy2000/math/blob/3def9827f0d08136cbc002038545e55084493608/research/hadamard-radial-quartic-repair-exact-syndrome.md). Finite point model only.
