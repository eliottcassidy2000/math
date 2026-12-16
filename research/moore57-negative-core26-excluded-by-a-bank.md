# The forced 26-cell negative core has no A-bank assignment

**Conditional finite exclusion.** In the [397-coclique program](https://github.com/eliottcassidy2000/math/blob/0ffed0813e78e79a2b07fd73bc0762704a98859a/research/moore57-397-coclique-rigid-negative-contact-core.md), the [forced 26-cell layout](https://github.com/eliottcassidy2000/math/blob/c0e5fda01e6d1bca8ccb46e54c238b8b43abb015/research/moore57-397-coclique-26-core-forced-border-and-deficiency.md) cannot occur. The proof reduces the putative core to 144 marked placements of eight sites, tests 1,680 labeled border choices, and finds zero admissible assignments to even one of its two boundary banks. This excludes this exact core size, not a 397-coclique with larger core and not the degree-57 graph. The [standalone exact replay](https://github.com/eliottcassidy2000/math/blob/e8fb51c613f3d187cb75daa6c692b75142a1138a/04-computation/moore57_negative_core26_a_bank_replay.mjs) has no solver dependency.

## The four small banks and the interior remainder

Use the square 5×5 with hole (0,0), two joined exterior cells x in row 0 and y in column 0. The four sites A_j=(0,j) and B_i=(i,0), with i,j∈{1,2,3,4}, have a perfect matching. Simultaneously index rows and columns so the matching is A_i—B_i. Write X and Y for the internal neighbors of x and y, respectively. These are disjoint permutation patterns of four cells apiece in the 4×4 block away from the hole axes: within each X or Y, any repeat of a row or column gives two common neighbors, one actual line hub and one core extra. Let Z be the remaining eight cells of that 4×4. For any pair sharing an actual row or column no path of length one or two in the core can connect it (sharing a line hub in the full graph forbids another common neighbor).

The extras and X∪Y have no two-step deficiencies, by the forced layout. From x, every B and Z cell must be reached through exactly one X; y already accounts for Y. Since x and all A share a row, no X adjoins A, and X adjoins neither X (triangle) nor Y (square). Each X has one B neighbor and two Z neighbors: it must send all three remaining edges to B∪Z, every B demands one such edge, and it cannot meet two B's because they share a column. Symmetrically, each Y has one A and two Z neighbors. Every Z has one X and one Y neighbor.

Each internal cell has degree four. Already the core accounts for xy, eight extra-to-inner edges, four edge pairs A_i—B_i, four X—B and four Y—A edges, and sixteen edges from Z to X or Y. The residual neighbors of each A lie in Z (other A share a row, extras and X are prohibited, Y and B already account for one each), and likewise for B. There are eight A-to-Z and eight B-to-Z edges. Each Z can meet at most one A and one B since each bank consists of points on a common line; thus every Z meets one of each. This exhausts all degrees.

Now X_i and Y_j in distinct rows and columns need a unique two-step path in the core, only possible through a shared Z. If they share a line, they cannot have that path. Thus the eight Z cells biject to the eight permissible X–Y pairs (two for every X and every Y). Each assigned Z differs in both row and column from both of its endpoints. The two Z sharing a given X or Y must themselves differ in both row and column.

Finally, each of the four labels A appears at exactly one Y and each B at one X. Let a(y') be the A label at Y-site y', b(x') the B label at X-site x'. Both are permutations. At a site (r,c) either label must avoid r,c: one prohibition is direct same-line adjacency and the other follows through A_i—B_i in two steps. For X-site x'=(r,c), the two Z around it must have the two A labels complementary to {b(x'),c}. The label c is on its column and cannot be reached; A_{b(x')} is already reached through B_{b(x')}; the other two A sites are permissible and x' has no deficiency. Cycles of length four prohibit repeating one of the labels for the two Z.

## Necessary tests used by the finite replay

1. Generate the two disjoint 4×4 permutation patterns X,Y (24×9=216 after the axes are fixed). List the eight permissible X–Y pairs. Assign to each pair one of the eight distinct Z sites, testing coordinate avoidance and distinct lines at both ends. The backtracker tries each assignment once: it chooses an unassigned pair with the fewest remaining sites, breaking ties in the named pair order; it branches over all those sites.
2. Independently list the permutations a,b avoiding the two forbidden labels per site. For each named X-site try the two ways of assigning its complementary A labels to its two assigned Z.
3. A label at Z cannot equal the column of Z (same-line adjacency), or the label of its Y-neighbor (triangle). Two Z with the same label must differ in both coordinates (they share an A neighbor), and two Z at the same Y cannot share a label (that would make a square).

No B assignments at the Z sites need to be chosen: these necessary A tests alone are inconsistent. The exact output is
```
layouts=216
xyPlacements=144
testedBorders=1680
localAChoices=522
validAPatterns=0
```
The 522 are border choices that pass the separate X-site label checks; the last simultaneous pair check rejects all their full A assignments. The replay tests all arithmetic with site indices 0–3 instead of 1–4. It ran as plain JavaScript and checks these counts by direct enumeration, not by claiming the full graph was searched.

An alternate combinatorial reading before the last rejection: each boundary bank A,B,X,Y induces a perfect matching on the eight Z through shared neighbors. Their four matchings, the row and column matchings on Z, and the remaining deficiency matching would form a 1-factorization of K8. These factors cannot be independently relabeled. Keeping the four named banks, rather than only the abstract 1-factorization, is what makes the present finite obstruction work.

## Related archive operations

- [Petersen named two-error list](https://github.com/eliottcassidy2000/math/blob/6dce847bde84838342374a6d98223ec2cd4a61c9/research/petersen-torsion-code-two-error-list-and-weight-hierarchy.md): a missing pair is part of a named code, not merely one unit of rank. Here it matters which Z labels would share two independent banks.
- [K4 disjoint switches](https://github.com/eliottcassidy2000/math/blob/18498bd5d5c916583c1859bdf5507c3065fc1ac3/research/k4-toothpick-chan-pak-and-signed-partner-read.md): two local orientations can pass each separate test but fail the linked one. The two A orders at each X are the literal switch choices in this reduction.
- [Moore branch erasure](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/moore57_exact_branch_erasure_20261201/README.md): use observed paths to replace an unknown matching by named intersection data. Here the surviving X–Y intersections force the finite eight-site bijection before touching the A assignments.
