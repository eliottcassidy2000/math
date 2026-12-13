# Four transverse edits have sharp direct-probe rate 48/25

Follow-up to [Ramanujan's local-span detector](https://github.com/eliottcassidy2000/math/commit/1c29d647425ef6b2bff51c03de940417ab81ed54), the [exact two-edit balanced banks](https://github.com/eliottcassidy2000/math/tree/c92d208a854d743811062631dd4b950d06a439cc/research/additive_seam_exact_transverse_probe_bank_20261213), and [Cauchy's three-edit bank](https://github.com/eliottcassidy2000/math/commit/e01c0ab48c9544950fff960062bf3c16e465016a).

Assume a known baseline and eight equally populated phases in the quotient F₂³. A transverse edit assigns a nonzero quotient form to an edited row. Named direct-edge probes return the parity of the two forms on the projected direction (unchanged rows have zero form), after subtracting the known baseline.

Let D₄(q) be the minimum fixed number of probes detecting every nonzero edit pattern on at most four distinct rows. Then
$$
 D_4(q)\ge \lceil48q/25\rceil.
$$
Equality holds on all q=200m with m≥7; at every sufficiently large balanced size, including powers of two, a bank uses at most 48q/25+784/25 probes. Thus the sharp leading rate is 48/25, rather than 15/8 for three edits or 2 for the simple four-matching bank. A fixed bank detects up to four edits exactly when it recovers arbitrary patterns on at most **two** rows, because a difference of two such patterns has at most four active rows and every such difference can be split that way. The detection lower bound applies also to deterministic adaptive worst-case detection along its unchanged branch.

## Lower bound

Delete intra-phase read edges, which always yield zero when measured relative to the baseline. Every local list of projected directions must span F₂³, so the minimum degree is three. A degree-three star can show any nonempty pattern of changed incidences. At a degree-four star there is exactly one nonzero scalar relation among its four directions. The support of that relation is its unique circuit, and a binary star signature is attainable precisely if its restriction to the circuit has even parity. In particular an edge outside the circuit can be the sole nonzero incidence.

Divide the vertices into four classes: L of degree three (size l), A of degree four with a neighbor in L (size a), B of degree four with no neighbor in L (size b), and H of degree at least five (size h). Let T be the sum of degree minus four over H. No two L vertices can be adjacent (two singleton signatures would cancel). A degree-four with a low neighbor must see that edge in its circuit; otherwise two singleton signatures would cancel. It has at most one such low neighbor, since a pair of those circuit incidences could cancel against two low singletons.

**No A–A edges.** If a proposed A–A edge is outside the circuit at both ends, two singleton signatures cancel. If it is outside at one end only, let the other end change this edge and its edge to L; the low neighbor and the other end supply the two singletons. If it is inside at both ends, let each A change it and its own edge to L; the two low ends can cancel their edges. If the low ends coincide, that one low star changes both incidences. All cases conceal at most four edits, so no such edge is allowed.

Write s for the total number of edges from H to L. A high row of degree D having u low neighbors has a three-dimensional star-signature code (its list spans). Shortening it to zero on the D−u other incidences leaves dimension at least 3−D+u. If any nonzero shortened word has weight up to three, those low rows can supply singleton signatures cancelling it, using at most four edits in total. In degree five this forces u≤2, and in degree six it forces u≤4: in a binary dimension-k length-u code all word weights sum to at most u·2^(k−1), contradicting minimum nonzero weight four at any of the excluded pairs (D,u). For D≥7 use simply u≤D≤(7/3)(D−4). Hence s≤7T/3.

All low incidences go to A or H, and every A has exactly one low neighbor, so a+s=3l. Each A has three remaining incidences toward B or H, as A–A is impossible. There are at most 4b+4h+T−s available such incidences. Substitute a+b+h+l=q to get 7l+6a≤4q+T. Then
$$
 25l\le 4q+T+6s\le 4q+15T,\qquad
 E=\tfrac12(4q-l+T)\ge48q/25+T/5 .
$$
Here E is the number of probes and the last inequality implies the claimed lower bound.

## A matching construction on 25 row types

Use circuit directions d₀,d₁,d₂,d₃ = 1,2,4,7 in the three-bit quotient. The type graph has four degree-three types L_v (v mod 4), twelve degree-four types A_(u,j) (u mod 4, j mod 3), and nine degree-four types B_(s,j) (s,j mod 3). Join A_(u,j) to L_(u+j+1 mod 4) with color d_u. For each s=0,1,2, join the same A to B_(s,j) with color d_(u−s−1 mod 4). Each degree-four star uses the full circuit, while L_v uses every direction except d_v, a basis.

Each type has copies indexed by (x,w) with x∈F₂³ and w∈Z/mZ. Lift a type edge of color d to matching (x,w)↦(x+d,w+v), directed from A to the other side, where v=0 on L edges and v=u s on B edges (integer multiplication before reduction). The graph is bipartite. Any four-cycle projects to a non-backtracking four-cycle of types, because each type edge lifts as a matching. A cycle touching L cannot exist: each A has only one low neighbor, and two A types sharing a B have the same j, for which their low labels differ. Thus only the A–B four-cycles in a fixed j need checking. Their voltage is (u−u′)(s−s′) up to sign, nonzero of absolute value at most six. For m≥7 no such cycle closes. The result has q=200m vertices, q/8 per phase, and E=384m probes, equal to 48q/25.

If a hidden edit pattern existed, include every edge whose nonzero rank-one star contributions cancel. Every edited vertex has positive degree in this graph, by span; all such edges join two edited vertices. On at most four vertices this graph is a forest by the girth bound. Every leaf must be in L, since the degree-four stars have even signatures. However two L vertices are at graph distance at least four: the graph is bipartite with all L on the same side and no A adjacent to two L vertices. No tree on at most four vertices has such leaves. Therefore the bank detects all four-edit patterns.

For an arbitrary sufficiently large q=8M, take m=floor(M/25)−1, so the remainder r=M−25m lies between 25 and 49. Cover those leftover eight balanced phase classes with a degree-four lift of K_(4,4): use even and odd phase classes on the two sides and voltages i j mod r for left and right indices i,j∈{0,1,2,3}. Its four-cycle voltage is a nonzero product of absolute value at most nine, so none closes. The same forest argument is even easier since there are no vertices with singleton signatures. Its cost is twice the number of remaining vertices, giving the stated additive upper bound. The constructions are disjoint; no cross-component cancellation is possible.

Run replay.js with Node. It checks star spans, degree-four circuits, low-neighbor separation, girth and exact counts on several finite lifts, including a dyadic-size combined bank. The construction and the lower bound apply symbolically at all sizes stated.
