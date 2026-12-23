# Exact two-erasure anchor capacity at the mark floor for q=3,4,5

At the two-erasure mark floor k=2q−1 for a q-symbol equality partition, one block has size one and q−1 blocks have size two. Identify a column with its near-perfect matching on k labeled vertices (the unmatched vertex is the singleton). A bank of columns is valid precisely when no two distinct columns have the same equality partition after deleting any two physical marks. The individual columns lose at most one whole block, as required.

## General packing equivalence and upper bound

Two distinct near-perfect matchings collide after deleting at most two vertices iff they share at least q−3 edges.

Necessity: deleting two vertices erases at most two edges of each matching. Any surviving edge must agree in the two punctured partitions. At least q−3 edges therefore coincide.

Sufficiency: remove q−3 or more common edges. At most five vertices remain; each matching on the residual vertices is near-perfect. Their symmetric difference has maximum degree two and consists of alternating even cycles and at most one even-length alternating path (the latter joins the two unmatched vertices if these differ). It has at most four edges. Each even cycle or alternating even path has a vertex cover of half its edge count; thus at most two vertices cover the entire difference, and deleting those vertices makes the surviving edge sets, hence equality partitions, identical. If fewer than two deletions suffice, one may add arbitrary additional deletions.

Consequently the code is exactly a packing of (q−3)-edge partial matchings by (q−1)-edge near-perfect matchings, such that no partial matching occurs twice. Each partial has exactly 15 completions, since five vertices remain and there are 5·3=15 ways to leave one unmatched and pair the other four. Double counting gives the universal bound
capacity ≤ (2q−1)!!/15
for q≥3. At equality each partial matching has exactly one selected completion. This is the actual combinatorial design behind the two-erasure requirement, not merely the conflict-graph degree estimate.

## Sharp first three rungs

q=3: every pair of columns conflicts, so capacity=1.

q=4: share zero edges, so an ordinary round-robin near-one-factorization of K7 works. On Z7 the seven near-matchings are { {t−i,t+i}:i=1,2,3 }, t∈Z7. Every edge occurs precisely once since 2 is invertible. Capacity=7, meeting the bound.

q=5: use the following SEVEN near-perfect matchings on Z9, leaving 0 unmatched, and all nine translates of every row.

|row|four paired blocks|
|---:|---|
|1|13 26 47 58|
|2|17 25 34 68|
|3|14 28 37 56|
|4|16 23 45 78|
|5|12 36 48 57|
|6|18 24 35 67|
|7|15 27 38 46|

Digits denote distinct vertices of Z9, not integers with decimal arithmetic. Each translate adds the same t modulo 9 to both endpoints of every pair, and the singleton becomes t. The resulting 63 columns share no two edges. Equivalently, the 42 translation orbits of two-edge partial matchings are partitioned by the 6 two-edge subsets of the seven displayed rows. There are 378 actual two-edge partial matchings, and the 63·6=378 named partials from the construction are all distinct. Hence it is an exact packing meeting the bound, and capacity=63.

Independent explicit certificate: construct all 63 translated matchings, sort their edge pairs, and insert each of their six unordered pairs of edges into a set. The set has size 378. For each of the 36 two-row erasure sets, the 63 surviving pair lists are distinct (2,268 checks). This proves the finite construction without trusting the search that discovered it.

## Implications and open rung

The q=3,4,5 capacities are 1,7,63 and all attain the same 1/15 fraction of the full near-matching universe. The 9-point code gives a concrete appearance of 63=2^6−1 at the two-erasure mark floor, independent of the previous Chan–Pak occurrence. The rank-two Petersen matching clock and the mod9 64-phase register now meet in a named 63-of-945 selection, not an identification of the unrelated objects. The seven displayed base rows also form a one-factorization of K8; the translation part preserves the unmatched mark instead of forgetting it. This is a literal cyclic gluing analogue of the odd 1/8 wedge modular overlap.

For q=6 the upper bound is 693; cyclic exact cover would require 63 base orbits on Z11, covering 630 partial-matching orbits, with 905 eligible base matchings. A brief exploratory search was not exhaustive; no conclusion about existence at q=6 is asserted. General equality and asymptotic density remain open here.
