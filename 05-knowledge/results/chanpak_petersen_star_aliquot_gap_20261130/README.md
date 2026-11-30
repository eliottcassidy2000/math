# The Petersen star sees 7 and 21; tournament closure fills neither

## The exact bridge

Use the repo's [marked disjointness model](../moore57_metagraph_seams_20261124/moore-tournament-holonomy.md): a vertex represents a marked directed odd cycle, and an edge means their supports are disjoint. Write
$$
Z_M=\sum_{P\subseteq M:\, P\text{ disjoint}}2^{|P|}.
$$
The [Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569) says this is the ordinary Hamiltonian-path count **when M contains all directed odd cycles**. On a proper marked family it need not be an ordinary count of any tournament.

The three neighbors of a vertex in Petersen have no edges between them: their marked cycles are pairwise intersecting. The marked packing sum is 1+2·3=7. Include the root, whose cycle is disjoint from all three, and the sum multiplies by 1+2=3, giving 21. More generally the two marked readouts for the neighbors and closed neighborhood of a vertex in a d-regular triangle-free graph are 1+2d and 3(1+2d). Thus the two gaps arise from the **same nested Petersen star**. The comparable Hoffman–Singleton readouts are instead 15 and 45, both ordinary counts (ordered joins of the four-vertex count 5 with one or two directed triangles).

These are actual markings, not a graph that is impossible to encode: for any simple disjointness graph, allocate a shared vertex to each nonedge, put it in the two corresponding cycles, and add private vertices to make every cycle odd and at least length three. Two cycles share at most one vertex, so their arc orientations never conflict and the partial orientation has a tournament completion. This argument also shows why the abstract marked disjointness graph by itself cannot certify an ordinary spectrum gap.

## The closure cost is sharp: 7→9 and 21→27

**Three pairwise-intersecting marked odd cycles force an extra odd cycle within their union of supports.** In the induced tournament on that union the marked cycles lie in the same strongly connected component. That component has order at least five, since orders 3 and 4 have at most one and two directed odd cycles respectively. By [Busch's strong-tournament lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf), it has at least nine Hamiltonian paths. If the three marked cycles were all the odd cycles on the union, their packing sum would be seven, a contradiction. In particular there are at least nine ordinary paths on the union. If a marked hub odd cycle is disjoint from the union, the full expansion contains all products of a pack on the union and a pack on the hub, giving at least 3·9=27.

Both repairs are attained. Take five vertices, orient them forward in a linear order except for the last-to-first arc, and mark its three triangles. The same arc and the three middle vertices form one more odd cycle, the pentagon, and these four cycles are the entire odd-cycle family. Thus the marked 7 becomes an ordinary 9. Join to a directed triangle, marking it as the hub: the marked 21 becomes an ordinary 27. The lower bounds are for the marked stars, not for arbitrary tournaments with counts above 7 or 21. In particular the earlier ordinary one-arc crosses 5↔9 and 19↔23 do not have to preserve this marking.

**Common-arc generalization.** If d triangles share the arc v→u, write x_i for their distinct middle vertices u→x_i→v. Every nonempty odd subset of the x_i supports some directed Hamiltonian path, hence closes to an odd cycle through v→u. Different subsets give different cycles. Thus a marking of weight 1+2d forces ordinary H≥2^d+1, and adjoining a disjoint odd hub forces H≥3(2^d+1). Both bounds are attained with the x_i transitive and, for the hub, an ordered join. At d=3 the new subset is exactly the triple of middle vertices. It is the information that the star has forgotten.


## The marked star still excludes 49

**The exact ordinary spectrum below 51 under this marking is 27, 33, 39, 45.** If the strongly connected leaf union and the hub lie in different strong components, their factors have odd counts at least 9 and 3. The only possible products below 51 are the claimed four. They occur by ordered joins of a directed triangle with five-vertex leaf masks 8, 12, 41, 40, which have counts 9, 11, 13, 15. Each has at least four directed odd cycles and any two intersect because they lie on five vertices.

If the leaf union and hub lie in the same component, its order is at least eight. [Busch's formula](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf) puts order at least nine at 75 or higher. If the order is exactly eight, the leaf union has five sites and the hub is a directed triangle. Scan the 32,766 nonuniform orientations of the fifteen cross arcs for each of the six strong five-vertex classes. No mixed orientation has fewer than 51 paths. In the lexicographic mask order 8, 10, 12, 40, 41, 76, the six minima are 53, 51, 65, 87, 77, 105. The least mixed count 51 is attained by leaf mask 10 and cross mask 8 (cross bit 3i+j is set when leaf i beats hub j, hub cycle 0→1→2→0). Its five-site leaf is strong and has at least four odd cycles, so the witness preserves the marking. Run `node mixed_scc.js` to regenerate the six classes and replay the scan.

In particular **49 exists as an ordinary count but cannot preserve this marking**. It is the first realized entry on the shifted aliquot ray. The first two holes and failure at 49 therefore have different meanings: 7 and 21 are impossible globally, while 49 only obstructs an attempt to keep the Petersen star throughout the construction.

## An ordinary-spectrum check: closure is not just one marking

For all tournaments the exclusion also follows from the existing [strong-component proof](../exclusion_7_21_20261103/README.md). More explicitly, strong-component counts multiply. For 7, a strong factor would have that count; [Busch](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf) reduces to order ≤4, where the strong counts are 3 and 5. Then a count 21 must have a strong factor of 21, which reduces to order at most six. The strong order-five spectrum is 9,11,13,15. To see the six-vertex exclusion directly in cycle signatures, fix a Hamiltonian 6-cycle (Camion) and run through the nine unprescribed arcs. In this chart write c for the number of directed triangles plus directed pentagons, and p for the number of disjoint triangle pairs. Then H=1+2c+4p. The complete slice c≤10 is:

| c | Possible p | H |
|---:|---:|---:|
| 6 | 1 | 17 |
| 7 | 0 | 15 |
| 8 | 0 | 17 |
| 9 | 0,1 | 19,23 |
| 10 | 2 | 29 |

The only potentially relevant signatures require c+2p=10; none occurs. In particular **six vertices can have ten odd cycles, but in a strong tournament that forces two disjoint pairs, not zero**. This is a certificate in terms of overlap, rather than a second direct Hamiltonian-path census.

## Twenty five-port windows and the count 640

Reuse the [pentagon-leave chart](../moore_pentagon_leave_20_640_20261130/README.md). Its q(q−1) remote sites give five-port words over q=d−2 symbols per coordinate, with every pair projection injective. Put a common arc v→u in a tournament on the port set and two new vertices, orient u→x→v for every port x, and order all ports transitively. Every remote word then defines a routing skeleton of five triangles on the common arc (five two-edge branches and the common return arc). Its seven-vertex window has 2⁵+1=33 Hamiltonian paths; the excess 32 counts twice its 16 nonempty odd subsets of ports. In Hoffman–Singleton, 20 such windows give a **sum of local excesses 640**. This is the same 32 per site as the tip-orientation cube: a five-bit word can be specified by a sign and an odd subset (toggle one fixed bit to switch parity).

When the windows are viewed in the same tournament, their singleton subsets repeat q−1 times; all triples and quintuples occur at most once by pair injectivity. So the selected odd cycles, counted without multiplicity, contribute only 2[5q+11q(q−1)] to the marked polynomial (all contain v→u). At q=5 this is **490**, not 640. At hypothetical q=55 it is **65,890**, not the incidence-weighted **95,040**. The host's *full* cycle set has additional nonlocal supports. This is the exact place where local pentagonal counts cease to add like ordinary path counts.

## The aliquot ray really leaves the gap

Put h_a=s(5·2^a)−1=7(2^a−1). It starts at 7,21,49,105,217,…; the first two entries are holes but 49,105 and 217 have explicitly verified ordinary witnesses. At a=7 the input is 640 and the output **889** is an ordinary count too, obtained from the one-apex spine word **10100101010** (1 means apex beats the spine vertex). Its tournament has a transitive deletion and all 444 odd cycles meet the apex. Thus even the very restrictive common-vertex disjointness profile can support the 640-derived value, whereas no markings of exactly three overlapping cycles are closed.

For completeness, one-apex words were completely screened for a=1,…,12. Normalize a word to start at its first 1 and end at its last 0: the discarded vertices are singleton components. With spine length n≥3, the two end contacts alone contribute at least 2^(n−2), so for h_a it is enough to try n≤a+4. If the previous prefix read as a binary integer is p and its last bit is b, a new zero adds p+b to H, and a new one adds nothing; then update the prefix. This follows by summing 2^(j−i−1) for each 1 at i before a 0 at j, with the contiguous 10 term increased from 1 to 2. Hits are exactly a=5,7,8,10,12 in this range. The negative cases a=3,4 are **only** restrictions on the one-apex model. Exact general witnesses use seven-vertex masks 894131 for 49 and 324274 for 105 (lexicographically ordered pairs, set bits backward); the script also checks an eight-vertex witness for the other readout 640+1=641.

There is an infinite propagation: h_(2a)=h_a(2^a+1); the second factor is the ordinary count of a nearly transitive tournament of order a+2, and ordered joins multiply. Consequently each seed exponent 3,4,5,7 gives a full doubling family. The first doubling 7→21 is different because it starts from a missing factor. This certifies infinitely many entries of the aliquot ray without suggesting that the marked Petersen calculation proves the rest of Chan–Pak.

Run `python3 verify.py` for the finite signature chart and all tournament witnesses.
