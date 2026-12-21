# The Paley(27) minority matching cover is an exact three-state transfer

Extend [Parmenides's signed trace-triangle return](https://github.com/eliottcassidy2000/abstract-structures/blob/8a1108eb31ec01b3c2d6b16933188150c145c57c/abstract-concepts/paley-27-trace-triples-elliptic-matching-holonomy.md) from triangles to all directed walks in the minority matching subgraph. The negative return **first appears on six**: eighteen simple directed base six-cycles have shift −1 and lift to single directed eighteen-cycles. The sign is relative to the given prime-field sheet translation.

## A global gauge

In F27 write an element as t theta + r eta + a, with t,r,a in F3, Tr(theta)=1, and eta traceless outside the prime field. The pair (t,r) names a triangle and a is its sheet address. Between successive traces t→t+1, the minority matching adds 1+s2(theta+(s−r)eta) to the sheet when the next label is s. This is from the norm polynomial in the linked construction. Newton's identity gives s2(eta)=−1, so this shift is c + b(s−r) − (s−r)². Shift all sheet coordinates at vertex (t,r) by −ct−br. In the new coordinates every matching adds just **−(s−r)²**. This is globally defined, including t=2→0 since the chart is over F3. Thus a closed base walk lifts with signed shift equal to minus the number of changes of r, taken modulo three. Same-trace arcs and majority arcs are not part of this matching cover.

## Walk transfer and equidistribution

Track one label-change by a formal z with z³=1. The transfer matrix from a trace layer to the next has 1 on the diagonal and z off it. Its eigenvalues are 1+2z on constants and 1−z twice on contrasts. For either primitive cube root ω, these two eigenvalues have the same cube:
```
(1+2ω)³ = (1−ω)³ = −3(1+2ω).
```
Therefore every nonconstant sheet Fourier component of the L-step matrix, for L=3m>0, is scalar. For any different initial and final labels in the same trace class, their L-step walks are **exactly equidistributed over the three shifts**, with 3^(L−2) walks per shift. For a fixed start and return to the same triangle, the number with sheet shift j is
```
3^(L−2) + (2/3) Re[ ω^j (1+2ω)^L ].
```
The positive power ω^j in this inverse transform accounts for a sheet shift being *minus* the number of changes. At length three the counts in shift order (0,+1,−1) are (3,6,0); at length six they are (63,90,90).

## Exact simple-cycle check

For unrooted simple directed base cycles grouped by length and signed shift:
```
length 3:  ( 9,18, 0)
length 6:  (63,27,18)
length 9:  (18, 0,54)
```
There are no further simple lengths in the nine-triangle base. Thus the entire simple Hamilton cycle census has 18 cycles splitting into three copies and 54 lifting to directed Hamilton cycles of length 27, all with shift −1; this counts lifts of *simple base cycles*, not all Hamilton cycles upstairs. A direct check using only label words:
```python
from itertools import permutations, product
for m, expected in [(1,[9,18,0]),(2,[63,27,18]),(3,[18,0,54])]:
    out=[0,0,0]
    for rows in product(permutations(range(3),m), repeat=3):
        word=[rows[t][j] for j in range(m) for t in range(3)]
        out[-sum(word[i]!=word[(i+1)%(3*m)] for i in range(3*m))%3]+=1
    assert out==[m*x for x in expected]
```
Division by m removes precisely the allowed choice of the starting vertex in trace zero. For example (0,0,0,1,2,1) along successive trace layers has four changes and shift −1.

This is a marked finite tournament calculation. Replacing the matching with the elliptic character sum discards the shift. The transfer argument does not assert a global elliptic-curve or Hodge equivalence.
