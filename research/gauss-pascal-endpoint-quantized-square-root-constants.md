# The square-root endpoint gap has a quantized limit; the first possible level is 1/22

For either bounded endpoint sign of the five-site nonreflection tie, liminf Δ/√q ≥ 1/22 along every unbounded sequence of odd bases. More precisely, every finite subsequential limit lies in the union
```
{ sqrt(j)/sqrt(108) + t : j≥1 an integer, t≥0 }
∪ { sqrt(ell)/22 : ell is a positive odd integer }.
```
The first set is only an enclosure. No attainment of 1/22 is claimed.

Use the [endpoint reduction and polynomial](pascal-five-site-endpoints-square-root-gap-all-bases.md), and the [expanded coefficients](gauss-pascal-five-site-endpoint-square-root-gap.md). By the marked profile estimates, along a finite-limit subsequence all offsets are O(√P), P=q/6, with D,E≤−1/2 and Δ=−B−D−2/3. Also L₃=54b−6e−6q−78 belongs to 6Z. The raw equation and the coefficient bounds show L₃=O(1), so fix its value along a further subsequence. This gives E=9B+O(1). Then L₂=108B²+O(1+|B|+|D|) and division of the trace by P³ gives 108B²/P→−L₃. Since E≤−1/2, any nonzero L₃ is −6j with B/√q→−√(j/108), proving the first enclosure.

When L₃=0, E=9B−13. The raw trace bound gives L₂=O(√P) and hence B²=O(√P) from its explicit quadratic expression. The improved coefficient estimates now give L₁=O(P), L₀=O(P^(3/2)), so L₂=O(1). Riemann's parity observation applies: write 6B and 2D as odd integers; L₂=3(6B)²−162(6B)+40(2D)+1176 is odd. Pass to a fixed odd L₂=ell. Then
```
D=−(27/20)B²+O(1+|B|),
L₁=−(29403/200)B⁴+O(1+|B|³),
ell=(29403/200)B⁴/P+o(1).
```
Thus ell>0. Because B=o(√P), Δ/√q converges to (27/20)√(200 ell/(6·29403))=√ell/22. The bounded sign/reflection correction vanishes at this scale. This calculation concerns formal Pascal ties, not prime gaps.
