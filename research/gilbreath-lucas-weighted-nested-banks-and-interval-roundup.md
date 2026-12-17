# Weighted exact Lucas repairs are nested; interval bands round up beyond equality

This extends [Hadamard’s all-optimal balanced-trie theorem](https://github.com/eliottcassidy2000/math/blob/bb2b19e873d9e84fd01b8f9569b67e737e3d20cd/research/gilbreath-lucas-all-optimal-cyclic-banks-and-forbidden-starts.md) on the same cyclic parity-support observer. A leaf can be unavailable or have a finite price for using its named start. Keep actual addition on Z/2^m, not XOR. Prices are per selected start, interchangeable across layer colors. Nothing here implies a bound on the original Gilbreath prime-2 wall.

## 1. Independent cheapest layers extend to all budgets at once

For each trie node let C(r) be the minimum total price for an exact r-cover of that subtree, and retain the marginal prices C(i)−C(i−1) in ascending quota order.
- At an available leaf the list is its one price; at an unavailable leaf the list is empty.
- At a missing bit, zip the two child lists, add their entries coordinatewise, and stop at the shorter length.
- At a set bit, merge the child marginal lists in sorted order, breaking ties by any fixed child order.

Induction proves that the returned list is nondecreasing and gives the exact minima. A missing bit needs the same quota in both children, so their prefix costs add. A set bit can use any quota split, and the r cheapest entries of the sorted merge respect both child prefix constraints, so give the optimum. Retaining the origin of each marginal constructs **one nested chain of minimum-price exact r-covers for every feasible r**, not a new optimum per budget. Furthermore the difference of consecutive banks is itself a clean tiling: their cyclic coverage functions differ everywhere by one. The algorithm takes at most O(N log N) list work and O(N) active storage if child lists are consumed level by level. Finite negative costs are also allowed because all queries fix the quota. The normalization makes no claim about color-dependent prices.

This nested selection is **not** dual to a nested optimum for the saboteur. For nonnegative deletion prices and target residual capacity at most r, let D(r) be minimum cost of removing leaves. A missing-bit node charges the minimum of the two child D(r) values (either child can limit it); a set-bit node takes the minimum over pairs of child residual quotas summing to at most r. The leaf initial conditions are immediate, so this is an exact min-plus dynamic program. It need not preserve convex marginals. Take N=8, d=6: the root bit is missing, the later two bits are set. Each child has three available leaves and one forbidden. The deletion prices are (1,100,100) and (4,4,4). The minimum costs of forcing a drop by 1,2,3 are 1,8,12. The uniquely cheapest one-deletion side and the uniquely cheapest two-deletion side differ. This is a tiny explicit example in which cheapest positive layers nest but cheapest adversarial cuts do not.

## 2. Allow surplus: exact prefix certificate for interval masks

Now let S={0,1,…,K−1} on Z/N, K≤N (the contiguous Lucas mask). Let a_i be the number of selectable named starts available at site i, so a_i∈{0,1} in the original model but integral capacities are allowed. Write x_i in [0,a_i] for the selected count. An r-repair asks that each length-K cyclic interval of start sites contains at least r; it can use more sites than the counting bound rN/K.

**For any fixed integer total k**, the feasible polytope has integer vertices. In particular exact minimum integer bank size is the ceiling of the fractional minimum, even with arbitrary unavailable starts, and optimizing a linear price at a fixed feasible k is an integral linear program. Proof: put x_i=F(i+1)−F(i), F(0)=0, and extend the potential periodically by F(i+N)=F(i)+k. Then capacity bounds and coverage become
```
0 ≤ F(i+1)−F(i) ≤ a_i;
F(i+K)−F(i) ≥ r.
```
When an index wraps, the respective integer k moves to the right side. These are difference constraints with integral right hand sides. A feasible potential exists iff the corresponding directed graph has no negative cycle. Shortest-path potentials provide an integral witness, or use total unimodularity of a transpose incidence matrix to get integral vertices for linear prices. If fractional optimum is z, enlarge one fractional witness coordinatewise to cardinality ceil(z) (which is at most the sum of integer capacities). It stays feasible, and the fixed-total argument rounds to an actual bank without increasing the count. This is not an assertion that the unrestricted interval-cover LP itself always has integer optimum.

One can use this certificate for a residue step S={0,b,…,(K−1)b}, b a power of two dividing N, by splitting into residue classes mod b. If S contains all top bits in a contiguous terminal run, first quotient by the subgroup they generate and replace each quotient leaf by its number of available lifts. After stripping any missing low bits, a single consecutive run of remaining set bits gives the interval case above. For multiple decoupled classes, round up **in each class**, then sum; a single ceiling of the total fractional optimum is not implied.

The excess over the counting bound is real. At N=8,d=3,r=1, allow just starts {0,2,5}. They cover all eight sites but no two do: a flat two-start bank must be antipodal and none is available. The trie exact capacity is zero, yet the prefix certificate produces the three-start surplus repair. The fractional minimum is also three, since each of the allowed starts has a site only it covers. The obstruction to equality is not an obstruction to repair.

## Archive transfers

- [Ferrers-layer capacity](https://github.com/eliottcassidy2000/math/commit/53465712fb88a8864ab02e1a5d5d1ba75753ed64): retain the named capacities where choices can be merged.
- [Mac Lane common-cut transport](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923): cheapest local cuts need not align across budgets; the tiny sabotage example shows the exact distinction.
- [Three-offset interval dual](https://github.com/eliottcassidy2000/math/commit/f67dc5bfe5170483a5c4b437c53f335aa9c3e2ea/research/gilbreath-three-offset-actual-prime-switches-and-interval-dual.md): put cyclic coverage in a common endpoint coordinate before bounding or rounding it.

The weighted theorem applies to all Lucas masks at exact coverage. The surplus rounding proof is for the stated interval/quotient family, not an unproved all-mask rounding assertion.
