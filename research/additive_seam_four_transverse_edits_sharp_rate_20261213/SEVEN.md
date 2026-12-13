# Seven edited rows have sharp direct-probe rate 159/80

In the same known-baseline, balanced binary three-bit quotient, let D₇(q) detect every nonempty pattern on at most seven distinct rows. Then
$$
 D_7(q)\ge\lceil159q/80\rceil.
$$
A finite family of balanced packets attains equality for q=320m at every sufficiently large m, and D₇(q)=159q/80+O(1) at general sufficiently large balanced sizes. The rate is still strictly below 2 probes per row. The argument extends the [six-edit layer](SIX.md); it is not an all-k theorem.

## A further boundary cannot branch twice

Use the classes L, A, C, H from the six-edit proof, and let B be the remaining degree-four class. Thus L (degree three) is independent; A has exactly one L neighbor and never meets A; C has exactly one A neighbor, never meets C, and has no L neighbors; B has neither L nor A neighbors. At a C–A edge the C incidence is in the circuit, as proved before.

A B row cannot have two C neighbors. For a proposed B–C edge, if the incidence at B were a coloop one could cancel its singleton by starting at C and either ending there with a singleton, or following the C–A edge and then possibly the A–L edge. This hides at most four edits. Thus B must see all its C edges in its circuit. With two such C edges, toggle both at B and carry each arm through C, possibly A, and possibly L. This hides at most seven edits. If two arms reach the same A, that star can toggle both entered edges when their circuit count is even, and otherwise can add its circuit edge to L. Shared low ends can toggle any subset of their basis edges. These paired arms are a valid cancellation even when their final rows coincide.

Mark the B vertices with a C neighbor and let their number be b₁. These have exactly one C neighbor. Write i,j for the A-to-H and C-to-H edge counts. As before, if s is H-to-L and T is the degree excess over four in H, the high-incidence budget gives i+j≤4h+T−s. The shortening bound from the six-edit case still gives s≤2T and h≤T. The three low layers satisfy
$$
 a+s=3l,\qquad c+i=3a,\qquad b_1+j=3c .
$$
Consequently
$$
 q\ge l+a+c+b_1+h
    = l+13a-4i-j+h
    \ge 40l-9s-15h-4T.
$$
So 40l≤q+37T and E=(4q−l+T)/2≥159q/80+3T/80. All degrees and inequalities are relative to a potential cancelling edit, not to the baseline's old affine-half counts.

## A matching 40-type packet

Start with a single low root type, and build three levels of its ternary tree (3,9,27 types successively). Use the four directions {1,2,4,7} as a circuit. The root uses three of them; each other internal type uses the three colors different from its parent color on its three child edges. Expand each type into the eight quotient phases and lift a tree edge with color d as the matching x↦x+d. Within each of the 27 top types, use the other three circuit directions for three internal phase matchings. This phase-expanded graph is simple and bipartite (each color changes parity), and has 320 vertices: eight degree-three roots and all other vertices degree four with full circuits.

Now lift the finite phase-expanded graph by a cyclic index mod m. Give each of its edges a distinct positive base-16 power as voltage from the even to the odd shore. A non-backtracking closed walk of length at most seven has a nonzero signed edge count, since otherwise it has at most three distinct edges, which cannot support such a walk in a simple bipartite graph. Distinct powers ensure a nonzero signed voltage, so for all sufficiently large m the lift has girth at least eight. Alternatively a small greedy integer voltage assignment works and can be checked directly, as in the six-edit replay.

In the graph containing only lifted tree edges, each component is a tree with exactly one low root. To move between distinct low roots in the full lift, a path must climb three tree edges, use at least one internal top edge, and descend at least three tree edges. Its length is at least seven. A cancelling support of at most seven edited rows is a forest by the girth, but all leaves must be degree-three low rows since the other stars use full circuits. A tree with two such leaves must have at least eight vertices, impossible. The packet has 320m rows, 636m probes, and 40m rows per phase; its cost is exactly 159q/80. A bounded-size balanced remainder can be handled by checking all pairs on it (leave at least eight rows per phase to allow unedited witnesses). This proves the claimed leading rate uniformly.
