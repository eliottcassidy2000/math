# Predicting the edited sites from cut entropies

**PROVED using finite-exact certificates.** Among 13-site chronological $-17$ windows modulo 65,537, two ordinary cut readings identify the displacement-39 window up to converse. For target $458759$, its pair of edits is unique among **all** unordered pairs of distinct arcs, including incident arcs. Among 12-site windows two readings identify the displacement-58 window up to converse. For $114695$, its triple is unique among all 45,760 three-arc choices. These predictions use the initial board alone.

Site labels start at zero. A mask $s$ selects sites with bit one. The raw entropy is the sum of the binary ranks of the two opposing adjacency cuts. Sample positions are $d\,61090^i\bmod 65537$. Each physical comparison follows the forward half-circle; replacing $d$ by $-d$ reverses all comparisons. The initial choice of phase thus models a finite positive trajectory shadow. [Clock and valuation itinerary](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md) · [Cut formula and global reconstruction](../fermat_signed_collatz_triangle_probe_20261202/ROUND.md)

| Sites, half-clock phase | Two observed mask/value pairs | Fewest other phases consistent with any one reading at this input | Edited unordered pairs | Target |
|---|---|---:|---|---:|
| 13, 39 | $106\mapsto2$, $2106\mapsto2$ | 10 | $\{5,10\},\{11,12\}$ | 458,759 |
| 13, 153 | $2710\mapsto2$, $40\mapsto2$ | 12 | $\{6,9\},\{1,12\},\{0,12\}$ | 57,351 |
| 12, 58 | $940\mapsto11$, $452\mapsto7$ | 67 | $\{1,6\},\{2,4\},\{2,7\}$ | 114,695 |
| 12, 147 | $1690\mapsto11$, $50\mapsto2$ | 77 | $\{0,8\},\{1,11\},\{10,11\}$ | 229,383 |
| 13, 278 | $680\mapsto2$, $415\mapsto11$ | 64 | $\{8,10\},\{2,3\},\{3,12\}$ | 917,511 |

The first two masks are $\{1,3,5,6\}$ and $\{1,3,4,5,11\}$. The enumeration ranges over all $32,768$ half-clock phases and all $2^{n-1}-1$ nontrivial cuts up to complement. At 13 sites any one reading admits at least ten phases of a *different* circular shape. The prior minimum-order uniqueness theorem excludes every such shape from reaching 458759 in two edits. Thus two queries are optimal even to certify that a successful intervention exists on this input. Under the stronger prior promise that the input has the one successful 13-site shape, the single reading $e(106)=2$ identifies the phase up to converse. The 12-site one-query lower bound here concerns phase identification only. [Minimum-order uniqueness](../shadow_entropy_prescribed_switch_20261202/DISTANCE.md) · [Short certificate replay](entropy_cuts.cpp)

## How to query a new table without knowing its phase

Given the labeled table from any circular tournament on $n\ge6$ sites, reconstruct a lift of its signed circular order. This determines its tournament up to converse. The public replay accepts an array indexed by subset mask and checks all its entries against binary ranks on the lift. It can also generate a table from a clock for demonstration. Reversing specified pairs commutes with taking converse, and reversing a Hamiltonian path gives a path in the converse. Every absolute post-edit count, including the choice of successful addresses, is therefore well defined.

For a subset $A$, let $E_i(A),S_i(A)$ count paths ending and starting at site $i$. Compute the endpoint contact matrix
$$U_{ij}=\sum_{A\ni i,\,j\notin A} E_i(A)S_j(V\setminus A).$$
In the presence of $i\to j$, cutting at that arc gives exactly $U_{ij}$ paths that use it. Reversing it removes those paths and adds $U_{ji}$, so the new height is $H-U_{ij}+U_{ji}$. After each possible first edit update the contact matrix. Testing all second pairs now predicts both edits from the table and the prescribed integer. Repeating once more predicts triples. The implementation directly recounts the full board for each reported answer. [Decoder](entropy_predict.py) · [Pair and triple predictor](double_spectrum.cpp)

For phase 39 at order 13 the counts with neither, only the first, only the second, and both flips are respectively $496615,512213,439101,458759$. Adding the changes predicted for each edit in isolation would miss by $4060$. Only one of 3003 choices works. For phase 58 there is exactly one successful triple and one ordering gives the strict descent $149453\to134155\to123517\to114695$. At eight sites and phase 39, two distinct, incident pairs of edits reach 63; the respective four-height squares are $(65,69,61,63)$ and $(65,61,69,63)$. The other two three-edit minima also have a unique address on their respective shadow: at $k=13$, displacement 153 has one successful triple among 76,076, and at $k=15$, displacement 147 has one among 45,760. At $k=17$ the two readings also select a unique triple among 76,076 from displacement 278. The full set of successful addresses can be canonical even when selecting one requires a further mark. For a precise relabeling criterion, on any component of isomorphic inputs a single equivariant choice exists exactly when the automorphism group of one input fixes an admissible address: transport that address by any isomorphism, and the stabilizer condition is precisely independence of the isomorphism. [Prior comparison with Maruyama's marked classifier and coherent diagrams](../shadow_entropy_prescribed_switch_20261202/PAPER.md)

## The four binary digraphs responsible for the mixed difference

Fix any set $F$ of distinct unordered pairs to edit. The alternating difference of $H$ over its edit cube cancels every Hamiltonian word that does not use all of $F$ as consecutive pairs. For a specified direction on every pair of $F$, a surviving word must traverse each resulting component as a single directed path. A directed cycle or an in- or outdegree greater than one gives zero. Otherwise contract each directed path to a block, keep unused sites as singleton blocks, and give distinct blocks $A,B$ the arc $A\to B$ precisely when the original exit of $A$ beats the entry of $B$. Both directions or neither can occur between two blocks. Cutting and expanding runs are inverse bijections with the Hamiltonian paths of this smaller binary digraph. Sum its path count with sign $(-1)^{\#\text{directions kept}}$ over all choices of directions. This is the forced-arc interpretation of the linear-forest expansion on a specified edit face. In particular all third-order interactions of three arcs incident to one site vanish: no Hamiltonian word can use those three. [THM-4757, linear-forest expansion](../../../01-canon/theorems/THM-4757-linear-forest-loop-expansion-of-hamiltonian-paths.md)

For the two old directions $5\to10$, $12\to11$, the eleven-site digraph counts in the order (old,old), (old,new), (new,old), (new,new) are $10764,2904,11352,7552$. The identity
$$10764-2904-11352+7552=4060$$
accounts for the whole departure from additivity. Each term counts words using both designated comparisons; this explains what is missing when two independent one-arc changes are added. The contraction replay checks the identity and compares all differences of orders one through three on every labeled four-site tournament with direct sums. [Binary-digraph and edit replay](interaction_check.py)

## Distances of the prescribed septuples

Let $r(k)$ be the minimum over circular parents of all orders and all landing tournaments of height $7(2^k+1)$. Let $r_*(k)$ require all changes to share one site. The infinite entry means no such landing exists with that restriction.

| $k$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $r(k)$ | 2 | 2 | 1 | 2 | 2 | 2 | 2 | 2 | 2 | 1 | 2 | 3 | 3 | 3 | 2 |
| $r_*(k)$ | $\infty$ | 2 | 1 | 2 | 2 | 2 | 2 | 3 | 3 | 1 | 2 | 3 | 7 | 3 | 4 |

For the incident row, deleting the common edited site leaves a circular board of height at most the largest target 458759. The inherited cutoff enumerates all 526 nontransitive deletion types through that ceiling. For a transitive deletion one can remove leading sources and trailing sinks from the landing. Either its height is one or the remaining first and last sites contribute at least $2^{n-2}$ apex paths, where $n$ is the reduced deletion order. It suffices to test the transitive orders $2,\ldots,20$. On each deletion the apex height is a quadratic in its outgoing bits. Evaluate this quadratic at every mask; the cost is the smallest Hamming distance to an outgoing mask giving a circular extension. Also test the deletion boards themselves for distance zero. This proves the second row over all orders. The replay emits a realizing block word and both masks for every finite entry. [Apex formula and exhaustive reduction](../shadow_entropy_prescribed_switch_20261202/ONE-EDIT.md) · [Simultaneous inverse](single_spectrum.cpp)

For the first row, the incident lower bounds already settle zero and one edit. Disjoint witnesses below and the incident constructions supply all needed upper bounds except the $k=14$ triple above. For the three consecutive negative cases, a bound on order from deleting two sites and an exact search over the remaining circular shapes exclude every disjoint pair. [High-order exclusion and three-edit witnesses](BOUNDARY.md)

| $k$ | Parent order | Phase | Two pairs to reverse, chronological labels |
|---:|---:|---:|---|
| 2 | 7 | 7 | $\{0,3\},\{1,2\}$ |
| 5 | 8 | 39 | $\{1,4\},\{2,5\}$ |
| 6 | 8 | 11 | $\{0,1\},\{2,6\}$ |
| 7 | 10 | 20 | $\{5,8\},\{7,9\}$ |
| 8 | 11 | 52 | $\{5,9\},\{6,7\}$ |
| 9 | 11 | 52 | $\{1,4\},\{6,10\}$ |
| 10 | 11 | 13 | $\{2,9\},\{3,6\}$ |
| 16 | 13 | 39 | $\{5,10\},\{11,12\}$ |
| 18 | 13 | 201 | $\{0,12\},\{4,9\}$ |

The last example gives $1879211\to1648797\to1835015$; the [extended all-order census](NEXT.md) proves that two is optimal. It also gives $r(17)=3$. At $k=3$ the two edits must meet: otherwise remove singleton strong components from a proposed landing of height 63. The height factors over the ordered strong components, and the global impossibility of 7 and 21 forces exactly one nontrivial component. It has at most eight vertices since the sharp strong bound at nine is 75 and increases thereafter. Its induced circular parent still differs in at most the two original disjoint pairs. The exclusion of cost one forces both pairs to survive, but the census through eight has no disjoint hit for 63. [Busch's sharp lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) · [THM-1370, all-order exclusions of 7 and 21](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)

Run from this directory. The last two commands enumerate disjoint pairs across all circular types in the stated orders. Clock representatives are accepted only after comparison with the exhaustive list of odd dihedral words. Subset counts after deleting one endpoint of each edit furnish safe pruning bounds.

~~~sh
python3 -B interaction_check.py
c++ -O3 -std=c++17 entropy_cuts.cpp -o /tmp/septuple-cuts
/tmp/septuple-cuts
c++ -O3 -std=c++17 double_spectrum.cpp -o /tmp/septuple-edits
python3 -B entropy_predict.py --clock 13 39 | /tmp/septuple-edits --predict 16
python3 -B entropy_predict.py --clock 13 153 | /tmp/septuple-edits --predict-three 13
python3 -B entropy_predict.py --clock 12 58 | /tmp/septuple-edits --predict-three 14
python3 -B entropy_predict.py --clock 12 147 | /tmp/septuple-edits --predict-three 15
python3 -B entropy_predict.py --clock 13 278 | /tmp/septuple-edits --predict-three 17
python3 -B entropy_predict.py --clock 13 39 --emit-table > /tmp/septuple-table.json
python3 -B entropy_predict.py --table /tmp/septuple-table.json | /tmp/septuple-edits --target 458759
c++ -O3 -std=c++17 single_spectrum.cpp -o /tmp/septuple-incident
python3 -B ../shadow_entropy_prescribed_switch_20261202/circular_heights.py --shapes | /tmp/septuple-incident --witness
/tmp/septuple-edits 5 13 19
/tmp/septuple-edits 14 16 15
~~~
