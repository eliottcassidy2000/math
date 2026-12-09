# The 8–9 seam: an eight-phase address, a seven-sheet lift, and the first physical closure

## The forced path is one turn cut open

The square-sum graph on \([1,15]\) has edges at sums \(4,9,16,25\), in counts \(1,4,7,3\). It is the path
\[
8,1,15,10,6,3,13,12,4,5,11,14,2,7,9
\]
plus the sole spare edge \(1-3\). The leaves are 8 and 9. The spare edge would take the short side of the unique 5-cycle \(1,15,10,6,3\), leaving that cycle's three other vertices unvisited, so the displayed path is unique up to reversal. At 14 the old tree has a junction at 3 and arms of lengths \(2,2,9\) to \(8,10,9\). Adding 15 joins sites 1 and 10, makes that first cycle, and allows removal of \(1-3\). The 5-cycle is an actual degree-two Moore subgraph, not a numerical analogy. See also [the published finite square-path example](https://faculty.weber.edu/aghoreishi/Math2925_F25/Math%202925%20Problem%20Solution%20Presentation.pdf#page=28).

Let \(R_s(x)=s-x\). The path alternates edges of label 16 with labels 9 or 25. Compress to the even-indexed sites:
\[
8,15,6,13,4,11,2,9.
\]
A two-edge macro step \(R_{16}R_9\) moves by \(+7\); \(R_{16}R_{25}\) moves by \(-9\). These are the same step \(-1\bmod8\). The list above reads \(0,7,6,5,4,3,2,1\bmod8\), every phase once. The middle site of each macro step is the 16-complement of the landing site; the only fixed site of \(R_{16}\) is the initial vertex 8, where there is no self-edge. Endpoint 9 is the last new phase, not the return phase.

The seven macro steps are \(+7,-9,+7,-9,+7,-9,+7\), net \(+1\). The two natural choices for the omitted eighth step are \(+7,-9\); from 9 these land at 16 and 0, respectively, not at 8. Both close the phase cycle mod 8, but the integer windings are \(+8,-8\). On a remaining mod-7 register that is \(+1,-1\), not zero. These omitted two-edge affine steps should not be called legal closures in \([1,15]\).

## Exactly the six 56-cycles and one 7-cycle, on address space

Place the eight phases above on each nonzero orbit of an order-eight multiplier \(\omega\) on \(\mathbb F_{49}\). There are \(48/8=6\) such orbits. Retain the seven-sheet clock over each phase using the mod-7 readings of the macro moves. Each closed base circuit translates its seven sheets by \(+1\) for the positive omitted step, or \(-1\) for the negative step. Thus each of the six circuits lifts to a single 56-cycle. At \(z=0\) the phase is fixed while a translation gives one 7-cycle. This recovers all \(343=6\cdot56+7\) addresses in the [trefoil Pell/Moore chart](https://github.com/eliottcassidy2000/math/blob/70250fa1a08a2f581d72dec58bcf2d972b84f72c/05-knowledge/results/trefoil_3_to_1_pell_carry_and_moore_56_chart_20261209.md).

The equality is stronger than matching sizes. On any one eight-phase loop, a shift of the mod-7 coordinate by a phase-dependent constant changes the eight listed increments to the constant sequence \(+1\) (or \(-1\) on the negative version): the two sequences have the same sum mod 7, so their differences are successive differences of a cyclic list of offsets. This gives an explicit change of frame to \((z,t)\mapsto(\omega z,t+1)\) on the positive version. The Pell normalization there has return \(+2\) rather than \(+1\); rescale the sheet coordinate by 2 to match the normalized return. This is conjugacy of a marked address action, not a claim that the 56-cycle has actual square-sum edges on these 56 labels or is a Moore automorphism.

## Positive physical closure preserving all 14 old edges

No single new vertex can attach simultaneously to 8 and 9: the two sums would be positive consecutive squares differing by 1. But two new vertices suffice:
\[
8\xrightarrow{49}41\xrightarrow{81}40\xrightarrow{49}9.
\]
This is also the earliest cutoff, even if arbitrarily many fresh intermediate vertices are allowed. At cutoff 40 delete vertices \(1,\ldots,15\) other than endpoints 8 and 9, since a preserving closure must use fresh interior vertices. The component reachable from 8 has exactly \(\{8,17,19,21,28,30,32,34,36\}\). This is checked from the only possible sums \(25,36,49,64\) with at least one fresh vertex; the external neighbors of 9 are \(\{16,27,40\}\), none reachable. At 41 the displayed path closes. It gives a cycle on a sparse 17-point set, not a Hamilton cycle on the whole prefix \([1,41]\).

### Both symmetric Pell seams and their Pythagorean markers

Impose equal outer square labels \(A^2\). Then the fresh vertices are \(u=A^2-8\) and \(v=A^2-9\). They are consecutive, and the middle square is \(C^2=2A^2-17\). Thus \(C^2-2A^2=-17\). Moreover \(u^2-v^2=C^2\): **the fresh sites themselves are the even leg and hypotenuse of the gap-one primitive Pythagorean triangle** \((C,v,u)\). The first closure uses \((9,40,41)\); the next gives the fresh pair \(113,112\) and \((15,112,113)\), with outer label \(121\) and middle label \(225\).

These equal-outer-label closures are exactly two Pell rails. Set \(U=3+2\sqrt2\) and \(z=C+A\sqrt2>0\). Multiplication by \(U\) preserves the norm \(-17\). Normalize to \(\sqrt{17/U}\le z<\sqrt{17U}\). Since \(2A\sqrt2=z+17/z\), in this range \(3\le A\le4\). Only \(A=3\) works, with \(C=\pm1\). So the rails start \(3\sqrt2-1,3\sqrt2+1\), and one forward multiplication gives \((C,A)=(9,7),(15,11)\). The initial \(A=3\) uses 0 and 1 and is outside the positive fresh-site problem. All further members are physical sparse closures. This ties the two original endpoint roles to the old primitive triples by a named reflection, not just by a shared appearance of 8, 9 or 15.
