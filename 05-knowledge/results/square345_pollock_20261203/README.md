# The square-sum contacts in the four-flip Pollock repair

**FINITE-EXACT.** Let \(Q_n\) be the simple graph on \(1,\ldots,n\) in which two distinct vertices are adjacent when their sum is a square. The three old square-sum paths identify the actual triangular increment in the repair. They also supply labels for all four reversed arcs on each of the two certified tournament hosts. Under a single labelling of each host, one new directed pentagon at the designated vertex has five square-sum edges. Its largest label is 45. [Earlier square-sum birth analysis](../square_sum_345_leech_divisor_balance_20261130/README.md) · [Rooted tournaments and the four physical flips](../paley21_quintic_ports_20261203/PORTS.md)

## What happens at 12, 18 and 19

Freeze the edges of \(Q_{12}\). For subsequent labels retain the births having exactly one earlier neighbor in the **full prefix**, evaluating that predicate before any pruning. Through 19 the surviving additions are 16, 17 and 18. Here are the same three components followed individually.

| Initial chain | Vertices at 12 | Retained edges added | Final edges |
|---|---:|---|---:|
| \(2-7-9\) | 3 | \(9-16,\ 7-18\) | 4 |
| \(12-4-5-11\) | 4 | none | 3 |
| \(10-6-3-1-8\) | 5 | \(8-17\) | 5 |

Thus the multisets agree and the first two lineages trade places. The first final tree branches at 7. In the full prefix, 13 joins 3 and 12, 14 joins 2 and 11, and 15 joins 1 and 10. At 19 the new contacts are \(6-19\) and \(17-19\). The full \(Q_{19}\) is connected with 20 edges; its 2-core, obtained by repeatedly deleting leaves, has three internally disjoint paths from 1 to 6, running through \((3)\), \((15,10)\), and \((8,17,19)\). These paths have **3, 4, 5 vertices and 2, 3, 4 edges**. Their pairs give cycles of lengths 5, 6 and 7. The pentagon already existed at 15. Taking just \([12]\cup\{17,18,19\}\) gives a third graph, with component edge counts \(3,3,7\). [Prior tripartition and exact graph conventions](../session147_square_sum_20261103/tripartitions/RESULTS.md) · [Full-prefix detours](../nine_wedge_cube_e61_20261129/SQUARE-SUM.md)

## The six-unit rise is measured at the same mark

Use \(F(j)=(j^3-j)/6=\binom{j+1}{3}\). In the square forest take \(j=1+\deg(v)\); on the tournament use \(j=1+d^+(v)\), the ordinary Pollock row rule. A one-degree gain contributes \(F(j+1)-F(j)=j(j+1)/2\). The three later leaves attach to old vertices 9, 8, 7 of starting degrees 1, 1, 2. Their three score increments on the original twelve vertices are therefore \(3,3,6\), totaling **12**. The marked 7 supplies exactly half. All three newborn leaves would contribute one each if included in the score, so the sum over the whole forest increases by 15. The distance interpretation gives a second check: \(F(j)\) is the sum of unordered pair distances along a path on \(j\) vertices. Extending \(2-7-9\) at 9 by 16 contributes distances \(1+2+3=6\). [Distance interpretation and independently switchable lineages](DISTANCES.md)

There is a single square-sum vertex birth with all three numerical changes. Select the induced graph on \([12]\cup\{16,17,20\}\) and then add 29. Its two neighbors are 7 and 20; each previously has degree two. Both old ranks go \(3\to4\), gaining six each. Vertex 29 closes exactly one pentagon through 7, namely \(7-9-16-20-29-7\). Thus the total old-site score gains 12, the marked score gains 6, and the marked undirected pentagon count gains 1. Even in the **full** prefix this is the first pentagon through 7: through 28, its neighbors are 2, 9, 18, with 18 a leaf; no member of \(\{14,23\}\) next to 2 is adjacent to a member of \(\{16,27\}\) next to 9. In the selected graph 18 is absent, which is necessary for rank three at 7 in this example. A choice of a subgraph changes degree-sensitive observables.

## All four tournament flips can use actual square-sum edges

Use the final upper step in the [five-stage constructions](../paley21_quintic_ports_20261203/PORTS.md). Exchanging right-hand labels 3 and 4 aligns the terminal coordinate chart. The three physical core arcs to reverse, in their initial orientations, are \(4\to3,\ 6\to7,\ 7\to1\) in right-local labels. The fourth reversal exchanges adjacent suffix ranks 3 and 4. The table assigns **integer square-sum labels** to these physical sites. It is a fixed relabelling at both ends, separate from the preceding alignment. The initial suffix rank-3 vertex is the marked one.

| Physical sites | New integer labels |
|---|---|
| Right-local \(4,3\) | \(9,16\) |
| Right-local \(6,7,1\) | \(8,17,19\) |
| Initial suffix ranks \(4,3\) | \(18,7\) |
| Left root, designated left outneighbor, right-local 2 | \(32,4,45\) |

The actual initial arcs in this labelling are
\[
        9\to16,\quad 8\to17,\quad 17\to19,\quad 18\to7 .
\]
Their endpoint sums are 25, 25, 36 and 25. The first, second and fourth are precisely the retained single-parent contacts. Of the two possible contacts at 19, choosing \(17-19\) makes the support of all four edits a length-two path and two isolated edges, exactly the incidence pattern of the physical reversals. Choosing \(6-19\) instead gives four disjoint edges. The mark labelled 7 now has the identical \(3\to4\) rank change in the square forest and in the tournament suffix.

The ordinary Hamiltonian count comes from the independent, rooted part of the calculation. For left profile \((h,R,e)\) the one-return-arc join evaluates a right dual of profile \((h_B,R_B,e_B)\) by \(hh_B+RR_B-ee_B\). In the final step its right profile changes from \((343,343,103)\) to \((343,343,91)\). With \(e=1\) this gives precisely \(+12\). The adjacent suffix swap raises one of the five rows by \(F(4)-F(3)=6\) and preserves all spanning path counts in the suffix. The [eight intermediate right boards](CUBE.md) show that no proper nonempty subset of the three core reversals even lands between the two target heights. The row identity is an endpoint statement. [THM-4866, one-return-arc join](../../../01-canon/theorems/THM-4866-single-cycle-floor-bottom-band-uniquely-hamiltonian-one-arc-lorentzian-joins-and-crevasses.md)

**A directed square-sum pentagon on the actual host.** In the terminal board the cycle
\[
                      4\to45\to19\to17\to32\to4
\]
has sums \(49,64,36,49,36\). Here \(17\to32\) is the unique cross arc returning to the left root, \(32\to4\) enters its designated outneighbor, and \(19\to17\) is the changed root-incident arc. With the initial orientation \(17\to19\) the cycle is absent. An undirected pentagon containing \(17-19\) first becomes possible at 45. Through 45 the possible extra neighbors of 17 are 8 and 32, and those of 19 are 6, 30 and 45. Among pairs from these two lists, only 32 and 45 share an admissible intermediate vertex distinct from 17 and 19, namely 4. This also proves uniqueness of the square cycle using the designated contact at its first possible prefix.

To complete both labelled certificates, assign the remaining core vertices distinct unused labels above 45 whose sums with **all eight** already labelled core sites are nonsquares. The verifier finds enough such labels inside each original host. Assign the other suffix sites the unused labels in increasing order; their position in the tournament is unchanged. Because the suffix is downstream, a directed cycle through the core cannot use it. The eight labelled core sites induce a square-sum graph with just the displayed undirected cycle, and no further core site meets those eight along a square-sum edge. Thus **on the entire tournament**, among directed pentagons supported wholly on square-sum edges through the mark labelled 4, distinct from the suffix mark labelled 7, the count goes from zero to one. This labelling is a construction, not an invariance under arbitrary permutations.

| Split prime \(p\) | Host sites | Ordinary Hamiltonian paths | All directed pentagons through mark 4 | Square-supported through mark 4 |
|---:|---:|---|---|---|
| 11,781,841 | 626 | 82,472,875 → 82,472,887 | 532 → 533 | 0 → 1 |
| 188,652,241 | 1,586 | 1,320,565,675 → 1,320,565,687 | 1,078 → 1,079 | 0 → 1 |

For the first host, 515 of the 532 old marked cycles survive, 17 disappear and 18 are created. Thus the square-supported pentagon singles out a concrete gain inside the net change. This count concerns ordinary directed cycles on five distinct sites, counted up to rotation. The square labels constrain the four chosen flips and the one marked cycle. The Hamiltonian counts still use every arc of the tournament. [Exact survival calculation](CUBE.md)

Two further square-sum births, at 28 and 29 on selected integer labels, predict increments of 30 in ordinary paths, 15 in the five rows and one marked pentagon. A separate four-flip tournament realizes all three: its height goes from 17,099 to 17,129, which is seven times the prime 2,447. A nine-vertex tournament realizes 2,447 itself. [Distance calculation and exact tournaments](DISTANCES.md#a-four-flip-tournament-for-the-second-case)

Run `python3 -B square_support.py` for the prefix controls, the first pentagons at 29 and 45, all oriented edits, the two bijections, five fixed marks, and all square-supported pentagons through the designated vertex. The two companion notes provide independent verifiers for distances and the intermediate tournament states.
