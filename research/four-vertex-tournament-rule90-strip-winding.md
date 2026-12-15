# Four-vertex tournament windows: two Rule 90 tracks and one winding bit

Use reversal bits relative to a **fixed directed reference** on the labeled edges. The sum of the three reversal bits on a triangle is its face mark, not the indicator that the resulting tournament triangle is directed cyclic. Switching at a vertex reverses its incident arcs. On one tetrahedron the four face marks XOR to zero: each of the six edge bits occurs twice. The face map has kernel exactly the vertex switches: choose a root and use the triangle conditions to express all other edge bits as sums of its incident bits. Thus the 64 labeled boards have eight face signatures of eight boards each. These are not the four tournament isomorphism classes. For instance, switch only vertex 1 of the transitive order 0<1<2<3; the triple 0,1,2 becomes cyclic without changing any face mark.

## Glue along the sliding windows

On a ring of N≥7 vertices keep the edges of cyclic forward lengths 1,2,3. They are distinct unoriented edges; the forward direction is the reference. Write their bit tracks A,B,C, and Sx(i)=x(i+1). Each window on (i,i+1,i+2,i+3) has faces 012,013,023,123, with tracks

    U=A+SA+B, V=A+SB+C, U+SU+V, SU.

All additions here are XOR, including at wraparound. Conversely, after choosing A freely, use B=U+A+SA and C=V+A+SB. Hence U,V are complete independent local coordinates even though the windows overlap. A switch word f adds (1+S)f to A; its action on B,C is determined by keeping U,V fixed. The image of 1+S on cyclic words is exactly the zero-parity subspace: integrating f(i+1)=f(i)+A(i) closes exactly when XOR A=0. Thus the switching quotient is exactly (U,V,H), where H=XOR A is the winding parity. In particular every compatible face record has two distinct switching classes, even the all-zero record. On an interval the same integration never needs to close, so the extra bit disappears.

## Overlapping Sierpiński cones

Apply D=1+S to each edge track, or equivalently XOR a board with its unit translate on the same labeled edges. This is Rule 90 in moving coordinates. The face map commutes with shifts, so on the switching quotient the update is (U,V,H) ↦ (DU,DV,0). A single local edge flip can feed both triangles, but the face constraints reduce propagation to two independent copies of the same scalar kernel. The shared triangular input cancels precisely when it appears twice. This says nothing about integer heights in a folded Gilbreath board.

Writing N=2^a q with q odd, one scalar track loses exactly m=min(t,2^a) bits by time t: in F₂[z]/(z^N−1), D^t multiplies by (1+z)^t and the multiplicity of 1+z in z^N−1 is 2^a. Its kernel has dimension m by division by the gcd. Each reachable quotient at time t>0 therefore has exactly 2^(1+2m) initial switching classes, or 2^(N+2m) labeled initial boards. In particular a ring of width 27 or 127 loses three quotient bits at the first step and no more thereafter; width 128 instead forgets the whole quotient by step 128. This finite-width contrast is about **ring sizes**, not the archived two-apex calculation at depths 27 and 127.

## Reproduce

Run [the checker](four-vertex-tournament-rule90-strip-winding-check.js) with Node. It exhausts 97,536 scalar time-state images for widths 7 through 12, checks the face commutation on every edge basis, and checks every possible nearest-edge word for the winding test.

Connections: [archive: 64 tournament addresses versus physical fold chambers](https://github.com/eliottcassidy2000/math/blob/791d1f5142e0fc76858b827b9ea9d9558520609a/research/ramanujan_gilbreath_depth_three_64_chambers_tournament_address_and_linear_defect.md); [archive: Rule 90 overlaps at depth 127 and Collatz](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-27-rule-90-overlap-depth-127-extreme-marks.md); [Wolfram's original modulo-two CA example](https://content.wolfram.com/sw-publications/2020/08/statistical-mechanics-cellular-automata.pdf).
