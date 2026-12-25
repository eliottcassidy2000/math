# Kemeny amplification: the first repeated-fiber patterns and a spectral concentration barrier

The [seven-site exact full-register collision](https://github.com/eliottcassidy2000/each-problem/commit/3ffc94d9410a909e7f35d309ecc65d99c2fa9d05) and [quadratic blow-up comparison](https://github.com/eliottcassidy2000/each-problem/commit/cba17818f73431c70b381b155f98a6ae779daa71) distinguish an inward substitution congruence from outward dilation. Here we identify the *actual missing repeat patterns* and give a stronger quantitative barrier to quadratic gaps when the common skew spectrum is diffuse.

Let founder row masks be
```
A=(40,65,67,70,15,30,49),
B=(96,73,67,5,15,30,56).
```
They have identical full disjoint path–cycle register but Kemeny minima 4 and 5.

## 1. Fourteen missing patterns in the first single-path discrepancy

Uniform transitive b-fold blow-up creates path words with possibly repeated outer vertices, but distinct physical vertices. Encode the equality pattern of an outer word by the restricted-growth string: its first new outer label is 0, the second 1, etc. For words with adjacent equal outer vertices, let a_i be lengths of their maximal same-fiber runs; a pattern with occupancies c_v has filling count prod_v (b)_(c_v)/prod_i a_i!. For consecutive unequal labels the required outer arc must exist.

Exact enumeration of all length <=7 walks with permissive equal-neighbor steps (and this run factorial weight) yields equality of the grouped occupancy/repeated-run profiles through length 6. At length 7, the only nonzero differences in those grouped profiles occur among words with no adjacent repeats, so their run factorial weights are 1. The following stronger refined census lists all fourteen differing restricted-growth patterns among words with consecutive labels distinct; difference is A minus B.

| pattern | A | B | difference |
|---|---:|---:|---:|
|0120345|133|131|2|
|0120314|72|74|-2|
|0123014|126|128|-2|
|0123042|78|84|-6|
|0123405|132|127|5|
|0123452|140|136|4|
|0123453|131|133|-2|
|0123412|126|124|2|
|0123415|146|142|4|
|0123451|128|133|-5|
|0123425|136|134|2|
|0123145|136|138|-2|
|0123143|72|70|2|
|0123024|72|74|-2|

The total difference on patterns with six different outer labels (one separated double visit) is +8. On five different outer labels with two separated double visits it is -8. Every other occupancy class cancels. Consequently the first path difference is exactly
```
8 b^5 (b)_2 - 8 b^3 (b)_2² = 8 b^5(b-1).
```
This explains why the first power b^7 cancels: the missing repeated-fiber information is not just the total number of revisits but an opposition between two distinct repeat partitions.

A second replay, replacing subsets of vertices by transitive doubles and leaving the others singleton, gives the following sums of H over all clone subsets of cardinality j. Exact integer DP:
```
j  A         B
0  131       131
1  3119      3175
2  37619     38355
3  294055    297679
4  1561393   1573841
5  5514917   5566061
6  11851225  12009881
7  11777541  12068637
```
All positive differences beyond j=0; in particular even averaged one-site doubling exposes the original blind register.

## 2. Single-vertex doubling detects a rooted cycle/path intersection

For any tournament T and marked vertex v, replace just v by a transitive pair, obtaining T[v->T_2]. Its full Hamilton count satisfies the exact identity
```
H(T[v->T_2])=H(T)+2 sum_(directed simple cycles C containing v)
                              H(T[(V\C) union {v}]).
```
Indeed if the two clones occur adjacently they must follow their single internal orientation. Collapse the two to v, obtaining a bijection with Hamilton paths of T. If not adjacent, the compressed word has v twice, every other vertex exactly once. The section between the two v occurrences is a directed cycle rooted at v; remove it and retain one v, leaving a directed path on the complementary vertices plus v. Conversely splice the rooted directed cycle into that path at v. The two clones can be assigned to the separated occurrences in either order, since no internal arc is used. This explains the factor two.

The distinguishing observable is a path–cycle configuration with *exactly one shared vertex*, not an extra term of the disjoint register. On the founders, summing the rooted counts according to cycle length gives:
```
length    3    4    5    6    7
A        358  314  208  144   77
B        376  306  226  144   77
B-A       18   -8   18    0    0
```
The total difference is 28, so the summed one-site doubling gap is 56, exactly as observed. More detailed marked variants could retain the position of the shared vertex within the residual path. The full disjoint register and equality of all-ones power moments simultaneously miss these one-overlap configurations.

## 3. A quantitative barrier in the spectrally diffuse regime

For an n-vertex tournament T let S be its real skew sign adjacency, S_ij=1 if i->j and -1 if j->i, and let ρ=||S||_op. Define J_n with entries +1 above its diagonal, -1 below, zero diagonal. Write N=binom(n,2). The exact Kemeny deficit from half the pairs is
```
N/2 - K(T) = (1/4) max_permutation P <P^T S P, J_n>_F.
```
It is nonnegative (take whichever of an order or its reverse has fewer backward pairs). By the singular-value trace inequality it is at most 1/4 sum_j σ_j(S)σ_j(J_n).

The singular values of J_n in decreasing order are bounded by C n/j. To see this explicitly, for z^n=-1 take v=(1,z,...,z^(n-1)). The adjacent row differences of J_n v are -(v_i+v_(i+1)), and the first row agrees with eigenvalue (1+z)/(1-z). The eigenvalues are i cot((2l-1)π/(2n)), l=1,...,n; ordering their absolute values proves the bound.

A simple operator-norm estimate would give O(nρ log n), but the tail can instead be charged to the exact Frobenius mass ||S||_F²=n(n-1). For any cutoff 1<=R<=n,
```
sum_(j<=R) σ_j(S)σ_j(J_n) <= C nρ(1+log R),
sum_(j>R) σ_j(S)σ_j(J_n) <= C n²/sqrt(R).
```
The second estimate is Cauchy–Schwarz and sum_{j>R} j^-2<=1/R. Since ρ>=sqrt(n-1) and ρ<=n-1, choose R=min(n,ceil((n/ρ)^2)). Thus
```
0 <= N/2-K(T) <= C nρ(1+log(n/ρ)).
```
If two tournaments have the same skew spectrum (or merely the same norm bound ρ), their Kemeny difference is at most the right side: both deficits lie in that interval. In particular **when the common skew norm satisfies ρ=o(n), the gap is o(n²)**, including ρ comparable to n/log n where the unsplit nuclear estimate does not suffice. Any exact-register quadratic-gap sequence with a common skew spectrum must have ρ/n bounded away from zero on the witnessing heights, and therefore trace(S^4) at least a fixed positive fraction of n^4. This is a spectral concentration barrier, not a uniform subquadratic theorem for all full-register collisions. The transitive blow-up founders carry macroscopic skew modes, so they are not ruled out by this inequality; rather their missing repeated-fiber probe is the issue.

## 4. Exact replay

The restricted-growth census is obtained by DFS over all permitted outer words of each length (at most 7^7), renaming a word's labels in order of first appearance. For the weighted nonadjacent versus adjacent classification, also record the occupancy multiset and the multiset of numbers of separate runs at each repeated fiber, and accumulate 7! divided by the product of run factorials. The scale 7! clears all denominators for length<=7. Comparing the resulting integer ledgers in both founders gives the two nonzero classes displayed above. The fourteen explicit patterns are the refinement of those two classes where every run is singleton.

To replay the one-site identity use Hamilton subset DP on complements and DFS directed cycles with their least vertex fixed as initial vertex. For each cycle length ell and each v on the chosen cycle, add H((V\C) union {v}) to the corresponding counter. The exact cycle-length vectors above follow. Direct full-board DP on each of the 128 subsets of doubled vertices independently gives the clone-subset sums.

Archive crosswalk: [H3 cube homology](https://github.com/eliottcassidy2000/math/commit/967b46d2b37710f296c1ba2fa38c7b6ee8a718e9) identifies a spectator relation before quotienting it; the cycle/path intersection here is a spectator identification *not* licensed by the disjoint register. [Marked higher Walsh shells](https://github.com/eliottcassidy2000/math/commit/a05135f5a6bc4f608a4763aa7820200bbf5915db) likewise retain specific run markers. [Gaussian carry matched-radix comparison](https://github.com/eliottcassidy2000/math/commit/aa7e54ae74689b2db2ae409190d9c34fd993a7c2) compares at identical arithmetic index while revealing a missing geometric state.

The exact full-register quadratic-gap existence question remains open. This provides a concrete missing observer and a quantitative necessary spectral condition, not a universal impossibility result.
