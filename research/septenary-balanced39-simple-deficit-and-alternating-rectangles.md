# Septenary width 39 has a regular deficit graph in the balanced anchored case

The [seven-symbol lower bound 39](https://github.com/eliottcassidy2000/math/blob/49fb7a44ac75abd2a94ec471fb75264ba836b4b4/research/septenary-rainbow-anchored-width-at-least-39-by-pair-surplus.md) allows repeated symbols. Here is a necessary geometry for an attaining **balanced** anchored bank: its point-transport matrix is **6J−D for the Fano incidence graph D on the two seven-point shores (proved below)**. Neither the point deficit 3 at a single vertex nor the deficit 2+1 split is possible. Moreover all pair-transport entries are forced except at induced two-edge matchings of D, and the remaining local unknowns are weighted K₃,₃ or K₂,₂ blocks with explicit row constraints. This does not establish existence or impossibility at width 39.

Use the auxiliary point to make each row a permutation of seven points. The coverage conditions give every k-set transport for k≤3, including triples using the auxiliary point by complementation. Write X for the point-transport matrix and C(S,R) for the pair-transport matrix. These count the very same 39 permutations.

## Point deficit must be simple

For any target pair R and any one source vertex i deleted, the six-site pair graph on the remaining vertices has weight at least 27 by the [integer weighted-K6 triangle bound](https://github.com/eliottcassidy2000/math/blob/3f1d59abbcf2bfdd9f20d77c0cd3add835789b9a/research/riemann-septenary-rainbow-anchored-lower-bound-unbalanced.md). The hypothesis is met: every source triple contributes at least five distinct target triples containing R, so its three pair-edge weights sum to at least five. Its full seven-site graph has weight 39, and deleting i subtracts exactly Σ_(v∈R) X(i,v). Consequently any two entries of a row of X sum to at most 12. The same holds in columns by reversing all permutations.

For a fixed target v, the sum of its entries on any three source sites is at least 15, since 15 target triples contain v. For sorted column counts, if the third count is five, the three least must all equal five; then the four largest all equal six by the pair cap and the total 39. If the third count is six, the five largest must all equal six and the least two sum nine. If it is ≥7, the largest two already exceed the pair cap. Transposing gives the same possibilities for each row. Thus D=6J−X is nonnegative with row and column sums three and each row is of type 1+1+1, 2+1 or 3.

When a target pair R has **no deficit** in source row i, the deletion graph has weight exactly 27. It is nine-regular by the [complete local equality census](https://github.com/eliottcassidy2000/math/blob/5d13ecf531765c115879ad0dbf305e04f5a283dd/research/septenary-anchored-rainbow-extremal-pair-graphs.md). In particular, for j≠i,
```
C({i,j}, R)= (Σ_(v∈R) X(j,v)) − 9 = 3 − Σ_(v∈R) D(j,v).
```
If source row j had all its deficit supported at one or two targets, put those targets in R (if only one, add any other target). The sum of deficits in those two target columns is at most six. Row j uses three of them, so at most three of the other six rows can have a positive deficit on R. Choose a deficit-free i. The displayed equation forces C({i,j},R)=0, violating pair coverage. The two concentrated patterns are impossible, proving simplicity.

## Local unknown pair entries

Fix target pair R={u,v}. Partition its source vertices by d_i=D(i,u)+D(i,v)∈{0,1,2}. Let r be the number with d_i=2. There are r double-deficit vertices, 2(3−r) single-deficit ones, and 1+r clean vertices.

- From clean to any other i the edge weight is 3−d_i, by the nine-regular deletion identity.
- From a double-deficit vertex to a double vertex the edge weight is exactly 3, and to a single vertex exactly 2. Indeed the triangle through any clean vertex gives these lower bounds. A double vertex has full degree 10; the lower bounds already use (1+r)+3(r−1)+2·2(3−r)=10, so all are equalities.
- Split the single vertices according to which of u,v they hit in D. A pair within one side has weight 1 by the preceding double-to-clean rule in the reversed bank. Only cross-side single pairs remain unknown. Subtract one from each of those weights. The remaining nonnegative matrix on two shores of size 3−r has row and column sums 4−2r, by the full degree 11 of a single vertex. A triangle having two single vertices on one side and one on the other has total at least five, so any two entries of a row or column sum to at least two.

For r=0, each sorted row or column is therefore (0,2,2) or (1,1,2). For r=1 it is (0,2) or (1,1). For r=2 the lone surplus is zero. For r=3 there are no single vertices. The remaining variables are only the two-edge alternating rectangles in D: the two source rows hit opposite members of R and have no second hit in R. The parity of the transpose does not have to be guessed; it is already in this two-sided pattern.

The argument transfers three exact observations rather than number coincidences: the [senary complement-transport rigidity](https://github.com/eliottcassidy2000/math/blob/534b5e7d56cd32dd9481226b67c0ab49ae163c2a/research/rainbow-senary-balanced-22-complement-transport-rigidity.md) uses actual pair transport to identify a deficit graph; the [local equality dictionary](https://github.com/eliottcassidy2000/math/blob/5d13ecf531765c115879ad0dbf305e04f5a283dd/research/septenary-anchored-rainbow-extremal-pair-graphs.md) supplies the exact degree rather than just the total; and [change-of-size marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) retain which vertex was deleted. The lower bound for **unbalanced** rows stays 39; this stronger structure is currently confined to balanced banks.

## Stronger consequence: the deficit graph is the Fano incidence graph

For a target point u, take the three source neighbors T=N_D(u) as a named triple. None of the **four surplus images** of T can contain u: the total number of images containing u is 3·5=15, already exactly the number in the mandatory 35 triple images. Thus for every v≠u,
```
Σ_(S⊂T, |S|=2) C(S,{u,v})=5.
```
Now put r=|N_D(u)∩N_D(v)|. Inside T there are r double-deficit vertices and 3−r single-deficit vertices all hitting u. The weights just proved are 3 between doubles, 2 between a double and a single, and 1 between singles on this same side. The sum for r=0,1,2,3 is respectively 3,5,7,9. Hence r=1 for **every** pair of target vertices. The seven triples N_D(u) on seven points therefore form the unique Steiner triple system of order seven (the Fano plane): they cover 7·3=21 distinct pairs, one apiece. In particular every local unfixed cross block is 2×2 and has surplus matrix
```
[t, 2−t; 2−t, t],    t=0,1,2.
```
So a balanced width-39 search has a single point-deficit skeleton up to relabeling, not all cubic bipartite graphs. This exact restriction does not say arbitrary choices of the 2×2 parameters are consistent with a common permutation bank.
