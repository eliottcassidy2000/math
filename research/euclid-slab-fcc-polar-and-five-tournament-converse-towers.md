# A cube slab, five converse states, and what ordinary automorphisms forget

Start from the [3-to-5 curvature atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md), the [FCC/BCC cubic parity archive](https://github.com/eliottcassidy2000/math/blob/40e08a9baea089e9130489f0d047c499b7e96015/research/riemann-cubic-parity-petersen-odd-even-metagraph.md), and the [ordered strong-component converse archive](https://github.com/eliottcassidy2000/math/blob/40e08a9baea089e9130489f0d047c499b7e96015/05-knowledge/results/session51_structural_errors_relational_packets_20261024/audit-converse-errors/REPORT.md). The two exact maps below use different carriers. What they share is the marked involution diagram.

## The slab is an octahedral ball on the FCC sites

Put m=2n≥2. In the cube [0,m]^3 take the middle slab m≤Σx_i≤2m and the two complementary strict corners. Central reflection ρ(x)=m·1−x fixes the slab as a set and swaps the corners. Center at x=(m/2)·1 and put
```
z = x−(m/2)·1,      y=(I−J)z,      (I−J)^−1=I−J/2,
```
where J is the all-ones 3×3 matrix. The slab's six vertices (the binary cube vertices of weights one and two, scaled by m) go to ±m e_i. Also (I−J)Z³ is exactly FCC, {y∈Z³: Σy_i even}: its determinant has magnitude 2, or use the displayed inverse. Hence the integer slab is precisely the even shells of the radius-m octahedral ball on FCC. On the dual side, polarity sends the octahedral shape to the cube, while the dual of FCC is BCC, Z³+Z(1,1,1)/2. This recovers both lattice-site marks whose Voronoi solids are the rhombic dodecahedron and truncated octahedron. It does not identify the slab itself with either Voronoi cell.

The L1 shell at radius r≥1 has 4r²+2 sites. Thus the slab has 1+Σ_(j=1)^n(16j²+2) sites. Each strict corner has binom(m+2,3) sites, split into the last layer Σx_i=m−1 of size binom(m+1,2) and the interior of size binom(m+1,3) (reflect for the other corner). For m=2, the slab is 19 and the corner split is 3+1; for m=4 they are 85 and 10+10. These are the decompositions 27=4+19+4 and 125=20+85+20.

The three piece labels become five if each cap is split into face layer and interior. The resulting involution is one fixed label and two exchanged pairs. Forgetting the layer gives one fixed label and one exchanged pair, with fiber sizes (1,2,2). Central reflection does not exchange an octahedron with its polar cube; the geometric duality here is a separate operation.

## A natural five-tournament family with exactly that diagram

Take **all nonstrong, nontransitive tournaments of order five up to ordinary isomorphism**. Their strongly connected components (SCCs) are linearly ordered, with all arcs pointing forward between successive components. There are no two-vertex SCCs. The only nontrivial SCC possibilities are the directed triangle Q and the unique strong four-vertex tournament R. Thus the five types, under converse, are:
```
fixed:          1 | Q | 1
exchanged:      Q | 1 | 1   ↔   1 | 1 | Q
exchanged:      R | 1       ↔   1 | R.
```
Uniqueness of R can be checked by taking a triangle and adding its fourth vertex: to stay strong it needs one or two outward arcs to the triangle, and the two options are isomorphic. A representative is 0→1→2→3→0 with diagonals 0→2 and 1→3; i↦3−i reverses it. The placement read (left end / middle / right end) induces the same (2,1,2) fiber split as the geometric coarsening. The marked Platonic pairs, these component placements, and the reflected cube pieces have the same abstract involution register, not a canonical identification of their metrics or graphs.

No tournament automorphism can permute the ordered SCCs. Q has group C3 and R is rigid: a nonidentity automorphism of a tournament has odd order, and on four vertices a 3-cycle would force a source or sink. Consequently all three Q-types have the identical ordinary iteration C3→C2→1; both R-types start at 1. The ordinary group and its tower erase the difference between the fixed Q-type and the exchanged Q-pair. They do not erase the nearby path-count distinction: paths concatenate along the SCC order, and Q has 3 Hamiltonian paths while R has 5 (in the representative above: 0123,1230,1302,2301,3012).

If one allows signed symmetries (arcs either all preserved or all reversed), only the fixed type has an extra coset. Reverse Q by a transposition and exchange the two singleton ends. This is an involution, and conjugation inverts the C3 rotations. Its signed group is S3, which is complete: the action on the three transpositions identifies every automorphism with an inner one. The other four signed groups are just their ordinary groups. This yields a precise tower discriminator: the marked fixed state has a complete signed group at rung zero, even though its ordinary group has the same iteration as the reflected triangle pair. Here iteration means repeated Aut up to isomorphism; the canonical inner map need not be injective for the abelian groups.
