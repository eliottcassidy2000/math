# Hamilton paths in a degree-57 Moore graph, its hosts and its ordered tournaments

**CONDITIONAL on existence.** Every degree-57 diameter-two Moore graph has a Hamiltonian cycle. Fixing any root and deleting one of its 57 branches, including the head and all 56 leaves, still leaves a Hamiltonian cycle on 3,193 vertices. The construction gives a way to turn any proposed set of Moore matchings into explicit spanning walks. The existence of a set satisfying all the Moore conditions remains **OPEN**. [Branch routing proof and constructor](ROUTING.md)

| Object on the 3,250 vertices | What is proved for each hypothetical support |
|---|---|
| Undirected Moore graph | At least $56!/2$ distinct Hamiltonian cycles. Every edge lies on such a cycle. At each vertex all but at most one pair of incident edges can be prescribed together. |
| Independently chosen directions on its 92,625 edges | Each of the six counts from 0 through 5 is attainable. The maximum $M$ over orientations satisfies $4.91\cdot10^{100}<M<5.5\cdot10^{3450}$. |
| Tournament from a total order, with graph edges backward and missing edges forward | Every order gives an odd count $H$ with $2^{20961}<H<\tfrac9{10}2^{26853}$. At least one order gives $H>2^{22308}$. |
| Paths marked by the number of Moore edges they use | For each $k=0,\dots,3249$ some order has a directed spanning path with exactly $k$ Moore edges. Summing the top coefficient over orders recovers the undirected support's ordered spanning-path count. |

The complete degree-57 spectra in rows two and three are **OPEN**. With the interpreting order fixed, a Moore edge is a backward arc. Whether that arc participates in a cyclic triple also depends on a third vertex. Counting paths as vertex sequences in their direction of traversal gives a strict separation between the two models. Even the smallest ordered-tournament count exceeds the largest possible sparse count by a factor greater than $10^{2859}$. [Sparse orientations](ORIENTATIONS.md) · [Constructing totals 0 to 5](FIVE.md) · [Tournament completions](TOURNAMENT.md) · [Edge-marked counts](COLORS.md)

## What the cyclic triangles tell us

**PROVED.** The labelled cyclic triples and the given order uniquely determine the entire degree-57 Moore graph, for **every** order. They still determine it if one vertex and every measurement involving it are erased, including which 57 edges to restore at that vertex. With up to 107 erased vertices and the surviving degrees supplied, they determine the induced graph on the survivors. Far-apart pairs are identified by how many cyclic triangles contain them. Known two-edge directed paths then determine further pairs one at a time. Diameter two rules out a large set of mutually ambiguous pairs, and the common degree settles the remaining isolated pairs. The input here is the full table of conditioned triangle probes. [Constructive reconstruction and erasure proofs](RECONSTRUCTION.md)

If the missing edges were required to avoid every cyclic triangle, girth five would force the tournament to be transitive. Under the order convention, every order puts at least 5,005,056 missing edges into cyclic triangles. The number of actual Moore edges in cyclic triangles has the exact spectrum 92,567 through 92,625. Some orders even put every pair of either kind in a cyclic triangle. Knowing *which third vertices* complete the triangles is what makes reconstruction possible. [Missing-edge counts and marked grid](CLEAN.md) · [Exact true-edge spectrum](CYCLIC-ARCS.md)

For the prescribed-count problem, the universal lower bound already places both $65,537$ and $7\cdot65,537=458,759$ below the possible Hamilton totals of these 3,250-site tournaments. To encode that particular pair using Moore data, a construction would have to change the tournament family, for example by restricting the vertex set. The five small sparse-orientation constructions treat a different observable. [Prior 13-site two-edit witness and uniform four-edit construction](../septuple_two_edit_growth_20261202/README.md) · [Common marked-product realizations](../shadow_entropy_prescribed_switch_20261202/FERMAT.md)

## The larger graph

A follow-up gives sharp Hamiltonicity thresholds for arbitrary deletions in the full 3,307-site host, 1,647 count-preserving paired deletions, and a sharp 27-path cover in a girth-five extension retaining all Moore edges. It also extends reconstruction without a degree list to 57 erased sites. [Paired deletion and ear constructions](../moore3307_paired_ears_20261203/README.md)

**PROVED.** There is an explicit 3,307-vertex graph in which a Moore graph exists exactly when deleting one specified spare branch and selecting edges gives a spanning, 57-regular graph of girth at least five. If the larger graph must itself be connected, 58-regular and have girth at least five, its smallest possible order, conditional on a Moore graph, lies in $[6500,9750]$. In a host with these girth constraints, two distinct Moore cores overlap on at most 58 vertices. In a cyclic host made of copies, a matrix of marked start and end counts computes the Hamilton paths that traverse each copy once. [Host constructions, intersection proof and transfer formulas](HOSTS.md)

The supplied finite check constrains a particular repair of seven saturated stars on a matching board. The host uses that same branch representation. The Hamiltonian argument uses one ring of perfect matchings and one chord, while the repair and existence question involves all interbranch matchings. This difference lets us prove Hamiltonicity for every admissible board without exhibiting an admissible degree-57 board. [Linked finite checks](https://github.com/eliottcassidy2000/math/commit/1f92069b0a51ad2985e121fa21456a92e5d16d03) · [Prior cochain and repair results](../moore_harmonic_cochain_tomography_20261202/README.md)

For the concurrent heptagon construction, erase its 14-site core. The column sums of the boundary incidence matrix give the only degree information our decoder needs: a survivor with $j$ core contacts has surviving degree $57-j$. Thus the labelled order, surviving cyclic triples and those contact counts recover all edges among the 3,236 survivors. Keeping the labelled contact sets also restores the entire graph, since the 21 internal core edges are prescribed. [Heptagon templates and boundary incidence matrix](../moore_heptagon_core_and_far_code_20261203/README.md) · [Erasure theorem](RECONSTRUCTION.md)

## Finite controls and reproduction

**FINITE-EXACT.** Petersen has sparse directed path counts $0,1,\ldots,7$. Completing it to a tournament as above gives 4,291 distinct totals ranging from 1,233 to 13,901. On the five-cycle the corresponding sets are $\{0,1,5\}$ and $\{5,11,13,15\}$. These controls exhibit both a gap and a gap-free sparse spectrum. The degree-57 synthetic controls below use arbitrary permutations at specified branch boundaries and test the constructive routing claims.

Run these commands in this directory with Python 3 and a C++17 compiler.

```sh
python3 -B routing_check.py
python3 -B two_path_gate.py
python3 -B five_gate.py
python3 -B orientation_check.py
python3 -B completion_bounds.py
c++ -std=c++17 -O3 completion_orders.cpp -o /tmp/moore57-order-census
/tmp/moore57-order-census
python3 -B colors_check.py
python3 -B clean_arcs.py
python3 -B cyclic_arcs_check.py
python3 -B reconstruction_check.py
python3 -B host_check.py
```
