# Blue and black lines erase the same topologies, at different triangle scales

**Proved for literal path-complement lines counted with multiplicity**, not single-arc moves or a uniform measure on unlabelled adjacency. At a topology-changing line, the blue triangle gain is n−2 with probability 1−O(n2^(-n)), but the black gain is 1+Bin(n−3,1/2) up to O(n2^(-n)) in total variation. Thus the gain is typically about n for blue and about n/2 for black, even though both land at the indiscrete topology.

## The topological quotient and mark

Fix a directed Hamilton spine on the vertices 0,…,n−1; every other arc is a tile. Complement all tiles to traverse a line. A line is blue iff its mask is invariant under the spine reversal-converse reflection (i,j)↦(n−1−j,n−1−i). Use the [archived explorer convention](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/04-computation/merged_metagraph_blue_black_lines_macmini_20260701.py), and keep the older [color convention distinction](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/07-reflections/metagraph-blue-black-even-odd-s675.md): the black label used here does not mean a condition on the converse types of two unmarked endpoints.

The reachability preorder gives a finite topology of suffixes at the strong-component boundaries (using upward-closed opens). Indeed the ordered strong components are contiguous on the spine, and a cut survives iff no backward chord crosses it. This is the specialization-preorder construction in [Barmak–Minian, §2](https://bibliotecadigital.exactas.uba.ar/download/paper/paper_00018708_v218_n1_p87_Barmak.pdf#page=3). Its finest tournament endpoint is the suffix-chain topology, not discrete. If instead we forget the order and take all unions of components, we get the saturation/partition topology, whose finest end really is discrete. The reachability topology is exactly the intersection of the path suffix topology and this partition topology. They agree at the indiscrete end. On the real line, the ordinary topology is strictly between the two extrema: the upper and lower **open** rays jointly generate it. This does not require confusing those rays with the closed principal upsets of the finite specialization preorder.

As [the archive observes](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/05-knowledge/results/merged_metagraph_purity_and_strong_core_20261020/PURE_BLUE_STRONG_CYCLE_REDUCTION.md), one of the two masks has the backward outer chord, closing the Hamilton spine into a cycle. So every line changing the topology has a unique nonstrong end. The marked topology walk projects to a star; it cannot visit an intermediate topology from another intermediate topology without passing through the center. The literal stars here complement the [refinement-lift construction](https://github.com/eliottcassidy2000/abstract-structures/blob/d4c1738bd34ee8b82e1e9d9a414fc521f8504432/marked-tournament-projection/reachability-star-and-cut-geodesics.md), which gives a different way to move between individual component refinements.

## Exact joint fibre formula

Let T_k=2^binom(k−1,2) for k>=1 (with the natural singleton value 1), and let s_k be the number of strong masks of order k (s_1=1, s_2=0). The first component gives s_k=T_k−sum_(j<k) s_j T_(k−j). Let g_k count reflection-fixed masks, g_0=1. There are floor((k−1)/2) fixed tiles among binom(k−1,2) tiles, so g_k is two to the power of half the sum of those counts. Put b_k equal to the number of blue strong masks (b_1=1); then
```
b_k = g_k − sum_(1<=j<=k/2) s_j g_(k−2j)   (k>=2).
```
For the subtraction, strip the first and last components of equal length j, choose the first strong mask, and obtain the last by reflection.

For more detail let S_k(z) count strong masks by z raised to the first outdegree. It is determined by S_1(z)=1 and
```
S_k(z)= z(1+z)^(k−2)·2^binom(k−2,2)
       − sum_(1<=j<k) z^(k−j) S_j(z) T_(k−j).
```
The first term enumerates all masks by the free arcs leaving the first vertex; in the sum the external vertices all lose to the first component.

For a nonstrong composition (k_1,…,k_r), r>=2, put f=k_1, l=k_r, M=n−f−l; any occurrence of a size-two part makes the fibre empty. Write G(z) for the generating polynomial of the increase in directed triangles from this nonstrong topology to the strong partner. The [archived triangle flux](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md) gives Delta=d_first−d_last−1. Reversing the path and conversing identifies last internal outdegree with k−1 minus first internal outdegree. Hence the gain is M plus the two first-outdegree readings in the two endpoint blocks, one after this identification. Components can be filled independently. Thus, counting all colors,
```
G(z) = z^M S_f(z) S_l(z) product of s_(k_i) over interior components.
```
The blue polynomial is zero unless the composition is palindromic. For a palindrome it is
```
G_blue(z) = z^M S_f(z²) · product of s_(k_i) over interior mirrored pairs
           · b_(central size) if there is a central component
```
(with central factor 1 otherwise). The black polynomial is the difference. This refines the [endpoint-degree shape and colour calculation](https://github.com/eliottcassidy2000/math/blob/c6d565290820d3f5ff980261c8928cb528913a72/research/tournament_reachability_topology_triangle_current_20261213.md) by an all-order component recurrence and identifies exactly how to weight the fibres. At z=1 the uncolored count is simply product s_(k_i). If an endpoint is a singleton it contributes zero to the gain; for a strong endpoint block of size >=3 its first outdegree is between one and k−2. These give positive gain for all n>=3 even when both ends are singletons (then M>=1). So a nondecreasing triangle walk cannot re-enter a nonstrong topology once it has reached the indiscrete core. The colors do not alter that order direction.

## Different typical jump sizes, with exponential error

Uniform mask counting is equivalent to uniform line counting for this calculation: a topology-changing line contributes exactly one weak mask. On unconditioned masks the cut i survives with probability 2^(1−i(n−i)) because all crossing tiles except the single fixed path edge have to point forward. Thus the weak probability is 2^(3−n)+O(n2^(-2n)): either exterior cut survives at leading order, simultaneous survival costs 2n−5 fixed bits, and every interior cut costs at least 2n−5. On the cut after the first vertex, the first is a source; the last outdegree is Bin(n−3,1/2), independently of fixing that cut. On the cut before the last, the last is a sink and the first outdegree is 2+Bin(n−3,1/2). In both cases the gain has distribution 1+Bin(n−3,1/2), using binomial symmetry. Replacing the weak distribution by the equally weighted two cut distributions changes total variation by O(n2^(-n)). Removing blue masks changes it by a still smaller error: as shown next, their relative weak-mask weight is O(g_n/T_n).

For blue masks the two exterior cuts are mirror partners. The common event fixes exactly n−2 reflection orbits. A cut i<=n/2 fixes i(n−i)−1−i(i−1)/2 orbits: start with i(n−i)−1 crossing tiles and collapse the reflected pairs lying wholly in the i×i rectangle common to the cut and its reflection. The same count holds at a central cut, deleting the central path edge and its fixed orbit. For 2<=i<=floor(n/2) this exponent is at least 2n−6 for n>=10, by concavity and the two endpoint values. So the weak-blue probability is 2^(2−n)+O(n2^(-2n)). Conditional on a blue collapse both end components are singletons except with probability O(n2^(-n)), and the gain is then n−2. The rates of topology-changing *lines* are twice the corresponding weak-mask probabilities, agreeing with the [leading fibre-density calculation](https://github.com/eliottcassidy2000/math/blob/9139844c69c40aac23de0a37a21571f850e5747d/05-knowledge/results/metagraph_triangle_flow_reachability_topology_20261213.md).

The extreme gain has an exact diagnostic: gain n−2 is equivalent to the first vertex being a source and last a sink (both exterior cuts survive). Such lines are counted by T_(n−2), of which g_(n−2) are blue, because the only remaining choice is the interior tiling. This fraction of blue among maximum-gain lines is tiny at large n, even though *within blue collapse lines* the maximum gain is typical. These conditionings are not interchangeable. Expected gain conditional on a blue topology change is n−2+O(n²2^(-n)); on a black topology change it is (n−1)/2+O(n²2^(-n)).

Exact [replay](https://github.com/eliottcassidy2000/math/blob/bc9c2b38085beee032dee2592430f9ec71a9f035/05-knowledge/results/replays/blue_black_reachability_fibres.mjs) checks every literal line through order eight. At order eight the numbers of topology-changing lines are 70 blue and 64,578 black; 1,978 blue and 981,950 black lines leave the topology unchanged. Nothing here bounds a signed walk on unweighted, loop-deleted adjacency.
