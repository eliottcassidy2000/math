# Exact fault budgets for the Petersen two-arc contact code

This is the **two-arc product** observer in the [five-point boundary dictionary](https://github.com/eliottcassidy2000/math/blob/0401e2af4074e7b82c18d2ae841c621597a50f19/research/heraclitus_five_mark_boundary_petersen_transfer_and_tournament_contact_code.md). It reconstructs the tournament up to *converse*. It is not the [four-arc cross-duad seam observer](https://github.com/eliottcassidy2000/math/blob/e3a0b5356247ed02c60c88ace781ef6fc4c6247f/research/tournament-seam-optimal-local-decoding-with-errors-and-erasures.md), which reconstructs up to switching and converse and has different noise budgets.

Let t=2e+s+1, with e arbitrary wrong reads and s known erasures. Allow repeated reads as separately scored positions. An invariant bank must have equal multiplicity on each orbit of contact addresses; it need not have symmetric noise. The exact minimum numbers of reads to recover the **whole** tournament up to converse are:

| t | arbitrary | C₃ invariant | C₅ invariant |
| --- | ---: | ---: | ---: |
| 1 | 9 | 9 | 10 |
| 2 | 11 | 12 | 15 |
| t≥3 | 5t | 15q+h_r for t=3q+r, where h₀=0, h₁=6, h₂=12 | 5t |

With at most one read per address only the first three rows t=1,2,3 are possible; at t=3 all three models cost 15. The 11-, 12-, and 15-read constructions for t=2 below are simple banks, so the table still gives those optima. In particular a single lost read has a genuine 11/12/15 symmetry surcharge, while a single incorrect read needs all 15 irrespective of symmetry.

## Why cut size is the exact noise metric

For two distinct vertex-sign assignments modulo global reversal, the differing set is a nontrivial cut of the Petersen graph. Each parallel read of a crossed contact contributes one position to Hamming distance. The minimum cut size λ is therefore exactly the code distance. If λ<t, erase up to s differences and split the remainder between two e-error budgets to produce one indistinguishable received word. If λ≥t, one can decode without enumerating all sign words: mark a root arc, and for each other arc use t edge-disjoint paths to it. XOR the bits along each path and take the majority among paths not hit by erasures. At most e path votes are wrong and at most s are lost, leaving a strict majority. Menger's theorem provides the paths, including with repeated edges treated as distinct parallel edges. The unmarked global sign remains the converse ambiguity.

## Unrestricted banks

For t=1 this is a spanning tree. For t=2 ten reads would give a connected 2-regular multigraph on ten vertices, hence a Hamilton cycle in the Petersen graph; two parallel reads would isolate their two endpoints and cannot help. To see the impossibility directly, use the two pentagons on A_i={i,i+1} and B_i={i+2,i+4}, whose edges step by 2 and 1 respectively, with matching spokes A_i—B_i. A Hamilton cycle must use two or four spokes. Two spokes force their indices to be adjacent in *both* orders, impossible. With four spokes relabel the missing one as index 0. Each pentagon then uses a two-edge path through index 0 and an edge on the other two vertices. These join through the four spokes to form two cycles instead of one. Eleven reads suffice: use the three paths between 01 and 03
`01–24–03`, `01–34–12–03`, and `01–23–04–13–02–14–03`.
Every edge lies on a cycle and every vertex occurs. Enumeration gives 60 labelled simple 11-read banks of cut size ≥2.

For t≥3 the singleton cuts give at least 5t reads. To attain this for t=3 use the whole Petersen graph. Every non-singleton cut has size at least four, and cuts of size four separate two adjacent vertices: on the smaller side with 3,4,5 vertices, absence of triangles and four-cycles bounds induced edges by 2,3,5 respectively. For t=4 add the five spokes once more; every singleton gains one and the other cuts were already ≥4. For t=5 add the ten edges of the two pentagons once more; every singleton gains two, and each adjacent-pair cut gains at least two. All t≥3 are sums of 3,4,5, and cut lower bounds add when read banks are superposed.

## Order three

Use F,A_i,B_i,C_i as in the five-point boundary note. For t=1 the 9-edge invariant tree works. For t=2 keep all edges except one B—C orbit. Removing F from this bank leaves a 9-cycle, and F is connected to three vertices of it, so all cuts have size at least two. Twelve is optimal since costs are multiples of three and the unrestricted lower bound is eleven.

For general t=3q+r, the fixed vertex has degree divisible by three, so its degree is at least t+(3−r) if r≠0, while all nine other vertex degrees are at least t. Dividing their sum by two and rounding up to a multiple of three gives exactly the table, for t≥2. When r=0 use q whole banks; when r=2 add the 12-read bank to q whole banks. For r=1 and t≥4, a 21-read t=4 bank is obtained by taking all 15 contacts and repeating the F—A orbit and one B—C orbit. Those six repetitions hit every vertex, so singleton degree rises to at least four. The other cuts were already ≥4. Add q−1 whole banks. This uses a fixed vertex's degree deficit, not just a numerical rounding of the t=1 bank.

## Order five: exact cut formula at arbitrary orbit prices

Give the A-loop, B-loop, and bridge orbits nonnegative integer multiplicities a,b,c per edge. The exact smallest cut is
`min(2a+c, 2b+c, 5c, 2a+2b)`.
The first two terms come from singletons, the third from separating the two pentagons, and the fourth from the pair {A_i,B_i}. If a cut is nontrivial on both cycles, each cycle contributes at least two of its own edges. If it is trivial on one cycle but not the other, at least one spoke crosses and the nontrivial cycle contributes at least two edges. The only remaining nontrivial cut separates the cycles. This proves equality.

The cost is 5(a+b+c). For t=1 a bridge orbit and one loop orbit are needed and enough. For t=2 the constraints imply c≥1 and preclude a+b+c≤2, so cost 15. For t=3,4,5 respectively (a,b,c)=(1,1,1),(1,1,2),(2,2,1) give the optimal lower bound 5t. Combine these for all larger t. The same four inequalities give a small exact integer program for positive nonuniform orbit prices, without needing to enumerate any cuts.

## Scope

The arithmetic resemblance is to a descent condition on a sparse marked bank: knowing each orbit total does not determine the smallest nontrivial cut. These are arbitrary binary errors on two-arc products and the distinction between the two cyclic actions is exact; neither the smooth four-sphere nor a Witt pivot inherits these noise budgets.
