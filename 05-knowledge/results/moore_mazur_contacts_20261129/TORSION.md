# Two arithmetic pentads force a third to be a pentagon

The fifteen edges of \(K_6\) give six viewpoints with five points and ten joining edges. From viewpoint \(v\), the five edges incident to \(v\) label the points. The other ten are their unordered pairs. Disjoint pairs of those ten edges form \(KG(5,2)\), the Petersen graph. The fifteen labels alone leave their incidence unspecified. The membership data in the attachment select an incidence configuration, and quadratic characters give a different selection on the Ogg primes.

## Three five-element sets on Mazur's fifteen torsion types

Use \(C_m\) for the cyclic group of order \(m\) and \(D_m=C_2\times C_m\) for \(m=2,4,6,8\). In the following lists \(1\) means the trivial group. Set
\[
 A=\{1,D_2,D_4,D_6,D_8\},\quad
 B=\{1,C_9,C_{10},C_{12},D_8\},\quad
 C=\{1,C_2,C_3,C_4,D_2\}.
\]
The sets select the noncyclic groups, the four groups excluded from complex elliptic K3 torsion, and the four nontrivial groups of order at most four, each augmented by \(1\). Shimada's equation (2.1) gives the classification over \(\mathbb C\) with a zero section. The interpretation of \(C\) by order is exact. On the smooth complex elliptic moduli problem, a marked point of exact order four has trivial stabilizer: for a nonidentity origin-preserving curve automorphism \(u\), the kernel of \(u-1\) has order at most three except for \(u=-1\), whose kernel has exponent two. Thus interpreting every member of \(C\) as a stabilizer obstruction would conflate different level structures. [Shimada](https://arxiv.org/pdf/math/0505140) · [Saito, Theorem 2.3](https://www.ms.u-tokyo.ac.jp/~t-saito/talk/eep.pdf)

**PROVED.** Suppose that the fifteen types label the edges of \(K_6\) bijectively. Require each of \(A,B,C\) to have the same degree parity at all six vertices, as in the repository's binary Hamming code on the edges. Require also that the complement of each of \(B,C\) have no three pairwise disjoint edges. Up to permutation of the six vertices, \(B\) and \(C\) must be stars at adjacent vertices and \(A\) must be a pentagon through their joining edge. Such a labeling exists, and there are exactly **1,728** inequivalent labelings of the individual named groups. [THM-4840, equal-parity-degree Hamming model](../../../01-canon/theorems/THM-4840-tutte-camion-dichotomy-for-arithmetic-square-class-banks-hamming-15-is-the-equal-parity-degree-space-of-k6-rank-6-prime-banks-unit-cayley-tournaments-c3-t5-p7-and-fano-chromatic-numbers.md)

Indeed, \(K_6\) has fifteen perfect matchings and each edge lies in three. Five deleted edges hit every perfect matching exactly when they hit each once. Any two disjoint deleted edges extend to a perfect matching, so a five-edge blocker consists of pairwise intersecting edges. Five such edges must form a star: if three pairwise intersecting edges fail to have a common endpoint they form a triangle, and no fourth edge meets all three. Conversely a star hits each matching exactly once. The same counting argument applies to \(2r-1\) deleted edges in \(K_{2r}\) for \(r\ge3\).

The two stars meet only in the edge labeled \(1\). The pentad \(A\) meets each star twice, at \(1,D_8\) and \(1,D_2\) respectively. Its common degree parity is therefore even. An even five-edge simple graph decomposes into cycles, and only one cycle of length five fits. Conversely put the two stars at 0 and 1 and take the pentagon \(0,1,2,3,4,0\). The three Venn intersections have the prescribed sizes. Fixing the ordered centers and the pentagon fixes all six vertices. The cells with interchangeable labels have sizes 2 (only \(A\)), 3 (only \(B\)), 3 (only \(C\)) and 4 (outside all three), giving \(2!3!3!4!=1728\). In particular, the parity condition and the blocking predicate determine a shape while retaining this genuine freedom about which types are disjoint.

For completeness, all 168 five-edge words of the code have the following three outcomes. The odd-degree cases have degree sequence \(5,1,1,1,1,1\) or \(3,3,1,1,1,1\). In the latter the two centers must be adjacent, each with two leaves. The complement counts are for the graph whose ten labels are joined exactly when their \(K_6\) edges are disjoint. [Finite census of all 3,003 deletions](torsion_duads.py)

| Deleted word | Number | Disjoint pairs in complement | Disjoint triples | Disjointness squares |
|---|---:|---:|---:|---:|
| Star | 6 | 15 | 0 | 0 |
| Two adjacent degree-three centers with four leaves | 90 | 19 | 4 | 13 |
| Pentagon | 72 | 20 | 5 | 15 |

## A shortest repair on ten marked labels

**PROVED / FINITE-EXACT shortest distance.** After deleting the pentagon the ten surviving pairs are five spokes to the unused vertex and five pentagon chords. The spokes form an independent set in the disjointness graph. Each spoke has degree three; each chord has degree five. Its only cubic spanning subgraph is obtained by deleting all five chord-to-chord edges: every spoke-to-chord edge is already required to give its spoke degree three. The resulting bipartite graph has fifteen edges, no triangles and five squares. Three ordinary two-edge switches reach Petersen with square counts **\(5,3,2,0\)** while preserving all fifteen pairs in number and keeping triangles absent. The zero endpoint is a cubic girth-five graph on ten vertices, hence Petersen. This is a control for the degree-57 problem on ten labels.

Number the surviving \(K_6\) edges in order \(02,03,05,13,14,15,24,25,35,45\) from 0 to 9. The old and new contacts in the three steps are

| Old two edges | New two edges |
|---|---|
| \(05,19\) | \(01,59\) |
| \(01,47\) | \(07,14\) |
| \(07,48\) | \(04,78\) |

Here a two-digit entry in the table refers to **indices** of the surviving edges. The [replay](torsion_duads.py) checks the path, all 100 possible single-switch graphs and all 4,151 different graphs exactly reachable in two switches (including the starting board). Even permitting triangles or more squares along these shorter paths cannot reach a zero-triangle, zero-square endpoint. The initial removal of five excess edges precedes the cubic search.

## Which nine records remain after correcting the rank column?

**CITED / FINITE COMPARISON.** If the family count at height \(H\) is of order \(H^{1/d}\), the PPVW model predicts the family limsup is at most \(C_T=1+\lfloor24/d\rfloor\). Its table in §8.3 gives \(C_T=2\) for each of \(C_9,C_{10},C_{12},D_8\). Their respective \(d\) are 18, 18, 24, 24. The 1 in the adjacent column was the then-known lower bound on the limsup from infinite families. Harron and Snowden give a positive counting exponent for each of the fifteen families. The four modest exponents still give infinitely many rational isomorphism classes. [PPVW, §8.3](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf) · [Harron and Snowden](https://arxiv.org/abs/1311.4920)

Using \(R_T\) for the published record lower bound on the individual-curve supremum, the comparison on November 29, 2026 has exactly six nonzero differences \(2C_T-R_T\). They are \(10,4,3,1,3,1\) on \(1,C_2,C_3,C_4,D_2,D_8\) respectively. Thus the nine equalities are exactly the types **outside \(C\cup\{D_8\}\)**. This includes the three non-K3 cyclic groups at \(R_T=4=2C_T\); \(D_8\) is at \(3=\tfrac32 C_T\). The heuristic limsup and a current record lower bound have different quantifiers. Neither gives a general upper bound of \(2C_T\) on individual curves. [Dujella's records](https://dujella.github.io/tors/tors.html) · [Earlier local independence certificates](../session97_overnight_arithmetic_carriers_20261029/ranks/README.md)

For the distinction between the historical prediction and the arithmetic limsup, Jaswal reports an infinite family of exact torsion type \(C_2\times C_4\) with rank at least six, exceeding that row's PPVW prediction of five. The three K3 rows with threshold three also have geometric rank zero on the K3 fibrations with the indicated torsion by Shimada's fiber configurations and Shioda–Tate. This supplies direct counterevidence to the proposed universal identification of thresholds with generic K3 rank plus three. [Jaswal's paper](https://manvirjaswal.github.io/papers/z2z4-rank-6/) · [Incoming six-tournament and K3 calculation](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md)

**Deduction in the incidence model.** The ten types outside \(C\) carry Petersen. The nine record equalities therefore carry Petersen with one vertex deleted, independently of the 1,728 labelings. Their disjointness graph has twelve edges and no triangles or squares. The marked odd-cycle packing weight at 2 is \(1+2(9)+4(12)=67\). Reinstating \(D_8\) restores three edges and raises that weight to \(1+2(10)+4(15)=81\). This comparison uses the membership pattern of known records at the stated date. Neither ranks of curves nor ordinary tournament Hamiltonian-path counts are preserved by labeling.

## The fifteen Ogg primes have a quadratic-splitting model

**FINITE-EXACT.** Among Ogg's fifteen primes, take as vertices the five \(q=2,3,5,7,13\) for which \(X_0(q)\) itself has genus zero. The ten other Ogg primes can label the ten edges bijectively while requiring for each assigned \(p\leftrightarrow\{q,r\}\) that \(p\) split in \(\mathbb Q(\sqrt{qr})\). This says precisely that \(q,r\) have the same Legendre symbol at \(p\). The split condition leaves 528 bijections. We choose two explicit optimization criteria: first maximize the number of edges on the minority side of the five signs, then maximize the number whose two endpoints are both quadratic residues. The result is unique. [Elkies, genus-zero levels](https://people.math.harvard.edu/~elkies/xisog.pdf) · [Aricheta, supersingular primes and moonshine](https://www.mathnet.ru/links/998cb222eb28915ee5b4873d5004634d/sigma1443.pdf) · [Exact assignment replay](ogg_edges.py)

| Prime \(p\) | 11 | 17 | 19 | 23 | 29 | 31 | 41 | 47 | 59 | 71 |
|---|---|---|---|---|---|---|---|---|---|---|
| Assigned pair | 3,5 | 2,13 | 5,7 | 3,13 | 2,3 | 2,7 | 2,5 | 5,13 | 3,7 | 7,13 |

All ten sign rows split the five vertices \(2{:}3\). The number of legal bijections by number of minority-pair assignments \(k=0,\ldots,7\) is \(44,100,144,120,68,40,8,4\). The four maximizers differ only by exchanging \(17,59\) and/or \(19,23\) between the same two pairs. The corresponding sign rows are opposite in each exchange, and choosing both pairs square in each case selects the displayed row. It has seven minority pairs and seven positive pairs. Petersen disjointness on the ten primes now means that the assigned squarefree radicands are coprime. The two optimization criteria are part of the construction. The prime \(37\), outside the Ogg list, also yields a \(2{:}3\) row.

**A two-predicate obstruction.** To identify the small torsion star with the five genus-zero levels and simultaneously identify the non-K3 star with 2 plus the four Monster primes absent from the Baby Monster, the shared label must be 2. Consequently \(29,41,59,71\) must receive the four edges incident to 2. Within that star, \(29,41,71\) have just the two admissible pairs \(\{2,3\},\{2,5\}\) between them. Away from the star, \(19,23,31\) have just \(\{3,13\},\{5,7\}\) between them. The two Hall obstructions use disjoint prime lists and disjoint edge lists. Hence keeping the two arithmetic stars costs at least **two failed splitting conditions**. Equality is attainable. One can assign the star as \(29\mapsto23,\ 41\mapsto25,\ 59\mapsto(2,13),\ 71\mapsto27\) and the other six as \(11\mapsto35,\ 17\mapsto37,\ 19\mapsto(3,13),\ 23\mapsto57,\ 31\mapsto(7,13),\ 47\mapsto(5,13)\), with only the \(71\) and \(31\) tests failing. Exactly \(3\cdot24=72\) two-star labelings attain this minimum. Here \(23\) in an image denotes the pair \(\{2,3\}\), and similarly for the other concatenated one-digit endpoints. This identifies what membership and splitting data can survive a joint map. [ATLAS order of the Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/spor/B/) · [Prior fifteen-label and Monster work](../outdeg_converse_descent_fifteen_20261116/FIFTEEN.md)

Run both standard-library scripts from this directory with `python3 torsion_duads.py` and `python3 ogg_edges.py`.

## Keeping the prime signatures while prescribing all tournament arcs

**PROVED.** For any tournament on an ordered list of vertices and any prescribed rows of five quadratic signs at \(2,3,5,7,13\), there are arbitrarily large, distinct replacement primes \(p_i\equiv3\bmod4\) with those rows for which
\[
 i\longrightarrow j\quad\Longleftrightarrow\quad (p_i/p_j)=1 .
\]
At the next vertex, choose \(3\) or \(7\bmod8\) to prescribe the symbol of 2. At each odd base prime choose a residue or nonresidue, accounting for the reciprocity sign to obtain \((q/p_i)\). At every previously chosen \(p_j\), independently prescribe the symbol of the new numerator \((p_i/p_j)\). All moduli are coprime if the replacement primes avoid the base, and all chosen classes are units. The Chinese remainder theorem and Dirichlet's theorem produce infinitely many choices. Quadratic reciprocity makes each new contact antisymmetric. This extends the [prior Selmer/Legendre tournament realization](../chanpak_affine_sieve_metagraph_20261122/MONSKY.md) by retaining an independent row of external splitting tests. It makes no assertion that the replacement primes are Ogg primes.

**FINITE-EXACT witness.** In the order of the ten Ogg edge primes above, use
\[
 1019,\ 1303,\ 2659,\ 5303,\ 38611,\ 64231,\ 111031,\ 183263,\ 307019,\ 860399 .
\]
These primes have exactly the ten original five-bit signatures, including all four minority-optimal assignments and their unique positive-pair refinement. Their mutual Legendre symbols reproduce the specified tournament with **13,963 ordinary Hamiltonian paths**. Append the consecutive triples
\[
 (926507,976127,1456703),\
 (1644451,1749191,1826003),\
 (2451947,3502511,14648663).
\]
Each is a directed triangle, and all arcs between blocks point forward. The count on these nineteen primes is **377,001**. The [certificate](prime_witness.py) verifies primality, all five-bit signatures, every tournament arc and the ten-site Hamiltonian path count. Run it from this directory with `python3 -B prime_witness.py`. The earlier 3,250-mark square-free equivalence still requires its independently specified disjointness graph. [Marked extremum](../moore_chanpak_inverse_20261129/NEIGHBORHOODS.md)

Using ascending Ogg primes as the identification with tournament labels \(0,\ldots,9\), the unique optimized prime assignment gives eight cyclically closed wedges in that tournament although all ten sites are balanced on its Petersen support. Optimizing wedge closure across all 528 splitting-compatible assignments gives fifteen closed wedges, attained five times. This experiment fixes the ordering of the ten tournament labels. Relabeling without that arithmetic constraint is the larger [Petersen-support census](petersen_support.py).
