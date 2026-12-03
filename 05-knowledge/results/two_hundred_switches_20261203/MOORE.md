# Two hundred oriented cycles and the price of removing the local fivefold symmetries

## The five-, ten-, and fifty-vertex tournaments

Write \(S\) for the cyclic tournament on \(\mathbb F_5\) with positive steps 1 and 2. Its successor is intrinsic: it is the outneighbor that beats the other outneighbor. On two copies of its five sites put the successor pentagon in one copy, the complementary pentagram in the other, and join equal labels. This gives Petersen. For a ten-address tournament take two copies of \(S\), direct all arrows from the first copy to the second, and reverse the arrow between their two origins. This host \(W\) identifies the two origins by their exceptional outdegrees 6 and 3. Use its named addresses \(P_i,Q_j\) to put five slots at each address. Internal edges connect slot differences \(\pm1\) in \(P\), and \(\pm2\) in \(Q\). Across shores match
\[
                 P_{i,x}\longleftrightarrow Q_{j,x+ij}.
\]
The result on 50 sites is Hoffman–Singleton. Independent verification tests every degree and every pair of vertices in both known graphs. [Earlier tournament products and coordinates](../moore_tournament_products_5_10_50_20261130/README.md) · [Hafner's construction](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v11i1r77)

## Exactly 200 oriented lifts, and which of the 200 address symmetries lift

**PROVED.** The two shores on five addresses each have \(\binom52^2=100\) unoriented squares in their complete bipartite crossing pattern. In the physical graph, following a square with address order \(P_i,Q_j,P_k,Q_l\) adds
\[
                  (i-k)(j-l)\ne0
\]
to the starting slot. Five turns give one simple 20-cycle: the four different fibres and the five successive slots in each of them are all distinct. The two directions give exactly **200 primitive oriented cycles up to cyclic rotation** whose projected walk repeats one quotient square. This convention distinguishes a cycle from its reverse. Each of the four nonzero translations occurs 50 times. Indeed each pair of cyclic-distance classes on the two shores contributes 25 squares. Equal classes have translation of absolute residue 1, unequal ones of absolute residue 2; reversing direction exchanges the two signs.

The two Pythagorean triples give \((313-113)=(312-112)=200\), the number of integer grid points in the Lee annulus \(7<|a|+|b|\le12\). The natural quarter-turn of this annulus acts freely, including its nonidentity square. On the graph cycles the symmetry \(i\mapsto2i, j\mapsto3j\), leaving the slots unchanged, has \(200,0,8,0\) fixed oriented cycles under its successive powers. Its square preserves exactly the four rectangles for which both pairs of indices are opposite, and on each it preserves both orientations. These actions distinguish the two 200-element counts even after forgetting the individual labels.

**PROVED.** The ten addresses carry a separate pair of marked cyclic orders, one from each tournament shore. The permutation group preserving the two undirected address pentagons as an unordered pair has order \(2\cdot10^2=200\). Exactly its 100 shore-preserving permutations lift to automorphisms of the slot graph with this address action. Each has exactly five lifts. For address maps \(i\mapsto si+a,j\mapsto tj+b\) with \(s,t=\pm1\), the lifts have slot maps
\[
      x\mapsto stx-sbi+c,\qquad y\mapsto sty+atj+ab+c,
      \qquad c\in\mathbb F_5.
\]
They preserve the crossing equation. Cycle isomorphisms inside each fibre must be affine in its slot, and the matchings require a common multiplier and leave just the single free constant. For a shore exchange between these two marked address pentagons the same internal cycle isomorphisms require common multiplier \(k=\pm2\). Inserting it into the crossing equation, the mixed coefficient of \(ij\) gives \(k=-st\); with these specified address orders, \(s,t=\pm1\) make this impossible. Other index slopes can exchange the shores in the full normalizer. [Prior 2,000-element normalizer and rectangle proof](../moore_pisano_shore_swap_20261202/README.md)

On oriented quotient squares the full order-200 address group has orbit sizes 50, 100, 50. The two unequal distance types merge when the shores can exchange. The subgroup that lifts keeps the distance on each named shore, giving four orbits of size 50. The translations and reflections independently move each index pair of a given distance to any other and can reverse the traversal. Thus 200 is both a cycle count and a group order, while the actual lift splits the middle orbit.

## What a 50- or 125-vertex address system could recognize

**Earlier construction, verified.** The strong tournament \(S[W]\) has 50 vertices, in five packets of ten. Decode a Petersen graph in each packet with its two synchronized origins. Its symmetric quotient \(B\) has diagonal 2, weight 5 on Petersen edges in a packet, 0 on the other in-packet pairs and 1 between packets. All rows sum to 57 and all 2,500 entries satisfy \(B^2+B=56I+65J\). An actual lift would require 65 sites per address and specific reciprocal edge relations giving exactly one route of length at most two between distinct physical sites. The two elementary two-bank constructions above cease to be Moore when merely enlarged. [Full quotient and exact site conditions](../moore57_petersen_packet_tournament50_20261130/README.md)

**PROVED.** Consider instead **125 equal equitable cells of size 26**. Let an address decoder act equivariantly under relabelling and assign its weighted quotient on these very same 125 vertices. Starting with the 125-vertex lexicographic power \(S[S[S]]\), such a decoder requires **at least 13 arc reversals**, even to produce an integral candidate for the Moore identity. Exactly 13 suffice to give the addresses a canonical labelling, so this necessary symmetry cost is sharp whenever the intended output exists. The sharpness concerns the address symmetries. It supplies no contact matrix or physical lift.

To prove the lower bound, let the proposed symmetric nonnegative integer \(B\) have row sum 57 and satisfy \(B^2+B=56I+26J\). Its diagonal equation minus its row sum gives
\[
 B_{ii}^2+\sum_{j\ne i} B_{ij}(B_{ij}-1)=25.
\]
Every entry is at most 5. If a cyclic permutation of five addresses fixing all others preserved \(B\), each fixed address would have constant entries toward those five. Their internal block would be the symmetric circulant with diagonal \(a\) and pair weights \(b,c\) at cyclic distances 1 and 2. Its zero-sum vectors extend by zero to an invariant space of \(B\); its eigenvalues on that space must be 7 or \(-8\). The two values of the circulant on that space are
\[
 a-\tfrac12(b+c)\mathbin\pm\tfrac{\sqrt5}{2}(b-c).
\]
Rationality forces \(b=c\), but now \(|a-b|\le5\). This forbids a single five-cycle supported on five addresses. The unedited tournament has 25 disjoint bottom fibres, each with such an independent rotation. Each reversal touches at most two fibres. Twelve edits always leave a prohibited rotation.

Here is an explicit 13-edit rigid tournament. Use triples \((g,h,k)\in\mathbb F_5^3\) and orient by \(S\) on the first unequal coordinate. Reverse the internal edge between \((0,0,0)\) and \((0,0,1)\). For each \(g=1,2,3,4\), also reverse the arc between each listed pair:
\[
 ((0,g,0),(g,0,0)),\quad ((g,1,0),(g,2,0)),\quad ((g,3,0),(g,4,0)).
\]
Every site is touched at most once. Before edits two sites in the same bottom fibre disagree on at most three other sites. Two in different fibres disagree on at least five sites in a third fibre and two in each of their own. These counts change by at most two, so a threshold of five disagreements still recovers the bottom fibres. Between fibres majority vote recovers the two-digit quotient. The same disagreement test recovers its five groups. Just one bottom fibre has no minority arc to another fibre; it identifies its group and that group's origin. The outer successor labels all five groups. In every other group its sole fibre paired to group zero identifies the middle origin. Every paired fibre has the unique endpoint of its minority arc as slot origin. For the exceptional fibre the internal scores 1 and 3 identify the two endpoints of its sole edit, restore the base orientation, and distinguish slot zero. Successor iteration recovers all three digits on the original 125 vertices. This proves rigidity by an explicit relabelling-equivariant inverse. It also gives the exact distance **13** from \(S[S[S]]\) to the set of rigid tournaments.

There is a different known 125-address model in which a shore bit supplies two copies of 125 labels, each representing a 13-site orbit. It requires an additional equitable split and a semiregular group action. Neither a 50-cell partition of size 65 nor either 125-address presentation is forced for every possible degree-57 graph. A faithful tournament criterion at the full order uses 92,625 marked arcs and requires their incidence Gram matrix to have nonzero eigenvalues 50 and 65 with multiplicities 1,729 and 1,520. The existence of marks with those data is exactly where the unrestricted problem remains. The November 2026 nonexistence result concerns constructions using a group of derangements. [Earlier 125-panel decoder](../moore_125_wilson_paired_cells_20261201/README.md) · [Full-order spectral equivalence](../moore_tournament_arc_response_20261201/README.md) · [Recent primary source and scope](https://doi.org/10.3390/math14234318)

Run `python3 -B moore_addresses.py` here. The verifier constructs both known small graphs, traces all oriented lifts, checks the 500 preserving automorphisms, evaluates the 50-cell quotient, builds the 125-vertex tournament and tests the 13-edit decoder under relabelling.
