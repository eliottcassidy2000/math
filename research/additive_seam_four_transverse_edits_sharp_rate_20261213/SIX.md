# Six transverse edits have sharp direct-probe rate 156/79

For the same known-baseline, balanced eight-phase setting, let D₆(q) detect every nonempty pattern on at most six distinct rows. Then
$$
 D_6(q)\ge\lceil156q/79\rceil .
$$
Equality holds for q=632m for every sufficiently large integer m. At all sufficiently large balanced sizes the upper bound is 156q/79+O(1). This also gives the sharp leading fixed-bank rate for **recovering up to three transverse edits**, by taking differences of two possible inputs. It is separate from [the five-edit rate](FIVE.md), from adaptive recovery, and from hypotheses that return only good/bad flags over odd rings.

## Two middle layers may no longer meet

Carry over the previous classes L, A, B, H (degree 3; degree 4 touching L; degree 4 not touching L; degree ≥5). Each A has one low neighbor and A–A is forbidden. By the five-edit obstruction, each B has at most one A neighbor. Mark the B vertices with an A neighbor as C; write c=|C| and now b=|B without C|.

**C–C is forbidden at six edits.** At a C–A edge, the incidence at C cannot be a coloop (outside the circuit): if also a coloop at A, two singletons cancel, and otherwise the low neighbor of A can cancel the other switched edge of A, hiding three edits. Now consider a C–C edge. If both incidences are coloops, cancel two singletons. If only one is a coloop, at the other C switch the edge and its circuit edge to A. Finish at A by a singleton if allowed, or by adding A's low edge and its low singleton; this uses at most four edits. Finally, if both ends of C–C are in their circuits, switch their A edges as well. Each A can use a singleton or pair with its low edge, for at most six edits total. If the two A ends are the same row, it can switch both edges directly when either zero or two of them are in its circuit; if exactly one is in the circuit also switch the low edge. The low row can always cancel any required subset. Thus the obstruction remains valid even with coincident endpoints.

Write l,a,h for the corresponding counts, T for the total degree excess over four on H, and s for the H-to-L edge count. A high star shortened to its low incidences must now have minimum nonzero weight at least six, since up to five low singletons could otherwise cancel it. As before its shortened dimension is at least 3−D+u for D the degree and u the low count. The weight-sum inequality implies u≤2,3,4 at degrees 5,6,7 respectively, and for D≥8 use u≤D≤2(D−4). Hence s≤2T and h≤T.

Let i and j count A-to-H and C-to-H edges. Then a+s=3l, 3a=c+i, and 3c≤4b+j because every nonparent neighbor of C is either an unmarked degree-four vertex or H. The high-incidence budget gives i+j≤4h+T−s. Combining and substituting the number q of rows yields
$$
 6c+7a+4l+s\le4q+T,\qquad
 25a+4l+7s\le4q+7T+24h .
$$
Using a+s=3l gives 79l≤4q+67T. Since E=(4q−l+T)/2, this proves E≥156q/79+6T/79.

## A 79-type attaining packet

Use four L types, three A children per L (12 total), and three C children per A (36 total). Label the directions by a four-vector circuit. The four L types omit four different colors and use the other three; each A and C gets all three colors other than its incoming one on its outward edges. Thus the 36 incoming edges at C are perfectly balanced among colors (nine each). Introduce 27 B types. For each color join the 27 C types not using that color for their parent edge to the 27 B types by a matching.

The four color matchings between C and B can be chosen sequentially with no repeated pair. At each stage the available bipartite graph on the 27+27 specified types has minimum degree at least 24 (at most three pairs at either endpoint have previously been used). A balanced bipartite graph with degree > half its side size has a perfect matching, directly by the two cases of Hall's inequality. So these type edges can be taken to form a simple bipartite type graph. All C have one A neighbor and three B neighbors, and all B have four C neighbors. Each A has one L and three C neighbors.

Lift every type to all eight phases and to an auxiliary cyclic index mod m, as in the earlier construction, using a distinct positive voltage 16^j for each of the finitely many type edges. Orient voltages from one shore to the other. Any non-backtracking projected closed walk of length at most six has a nonzero signed edge-count vector: otherwise it would use at most three distinct edges, whose support would be a tree in this simple bipartite type graph, in which a closed non-backtracking walk is impossible. The largest nonzero digit of the signed count dominates the smaller ones at base 16 (coefficients are at most six in magnitude). Choose m greater than six times the sum of all the voltages. None of those short projected walks can close in the lift. It follows that the lift has girth at least eight.

All circuit vertices have even star signatures, so any hidden pattern on at most six rows must have a cancellation forest with two low leaves in some component. Different low rows are at distance at least six: they have unique-parent children A, whose remaining neighbors C have just one A parent, while C vertices have no C neighbors. Thus such a forest would need at least seven vertices. The packet has q=632m and exactly 1248m probes, attaining the lower bound. At a large arbitrary balanced size leave between 79 and 157 rows per phase for the remainder and use a regular four-circuit lift of K_(4,4) with sufficiently large girth as a filler; alternatively use all direct probes on this bounded-size remainder (a complete phase-labeled read detects six sparse edits once each phase has more than six copies, since every active row then has an unedited witness for each nonzero direction). Either way the surplus is an absolute constant.

This is a fixed-size packet with an explicit elementary voltage bound; it does not claim an exact rounded formula at dyadic sizes or a sharp numerical bound on the residual constant.
