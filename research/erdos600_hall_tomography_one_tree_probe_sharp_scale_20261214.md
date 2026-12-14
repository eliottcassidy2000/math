# One tree probe recovers the Hall profile, at the sharp size scale

For every H there is a **single connected bipartite tree** Q_H, fixed in advance, whose external witness saving distinguishes all Hall profiles with both shores at most H. The optimal vertex count of such a one-probe design is
```
exp(Theta(H^(2/3))).
```
The lower bound holds even for arbitrary probe graphs and even when the unknown components are trees. This is exact tomography of the external interface, not a solution of Erdős #600.

## Count the records, not the underlying graphs

The canonical Hall profile in the [product formula](https://github.com/eliottcassidy2000/math/blob/11659170d5aa7078da91cc09eb8f1eb9e6994db2/research/erdos600_hole_component_tensor_hall_witness_compression_20261214.md) gives one positive integer pair per occupied primitive slope, with distinct slopes sorted. Thus a profile is a nonnegative integer multiplicity m_(a,b) of each primitive positive pair (a,b), subject to sum a*m and sum b*m at most H. Isolated vertices do not belong to the live interface.

Let M be the number of profiles. For t>0 the common exponential tilt gives
```
log M <= 2Ht + sum_(r>=1) (1/r) sum_(a,b>=1) exp(-tr(a+b))
      <= 2Ht + t^(-2) sum_(r>=1) r^(-3).
```
The inequality even includes nonprimitive pairs. Choose t=H^(-1/3). Conversely pick L=floor(H^(1/3)) and take any subset of the primitive pairs in [1,L]^2, each with multiplicity one. Each shore total is at most L^3. There are at least (1-sum_(d>=2) d^(-2))L² primitive pairs, by the elementary union bound on a common divisor. This proves log M=Theta(H^(2/3)).

## All these records have connected tree realizations

A single block (a,b) has a uniform coupling: partition [0,1) into a source intervals of length 1/a and b target intervals of length 1/b, and use overlap lengths. The positive support is a forest: scanning the interval introduces at least one new vertex at each new edge. At a common boundary it starts a new component. Join these components with arbitrary cross-shore bridges to make a tree, preserving the uniform coupling. This graph has a single Hall block, since every source subset expands by at least b/a and the whole shore attains that ratio.

Make one such tree per slope, sort by increasing b/a, and join consecutive blocks by one edge from a later source to an earlier target. The union is a tree and keeps the prescribed Hall profile. In fact, in the surviving graph any source set meeting a block of larger slope has expansion strictly greater than the first slope, by the diagonal couplings on disjoint target blocks. The whole first source block has no later targets and attains the first slope. Remove it with its targets and iterate.

## Compress the finite bank into one connected probe

By [complete-bipartite tomography](https://github.com/eliottcassidy2000/math/blob/113b963e4ecd3b5a780ae880078ffa5a473c6f25/research/erdos600_hall_profiles_star_probe_tomography_20261214.md), the vector of integer savings for a bank of O(H²) distinct rational slopes determines the profile; each bank block has O(H) vertices. For each bank block choose an independent integer multiplier in [1,M²+1]. For a particular pair of distinct profiles, fixing all but one coordinate at which their integer vectors differ leaves at most one multiplier causing the two integer dot products to agree. By union bound over fewer than M² pairs, there are multipliers separating all profiles. Multiply each probe block's pair of shore sizes by its chosen multiplier, then realize the resulting list as a single tree. The tensor formula reads exactly that dot product. Its size is O(H³(M²+1)), which has the claimed exponential scale. This establishes existence, with a finite search if an actual deterministic bank is needed; no polynomial-time selection claim is made.

Finally a fixed probe of n vertices has at most Hn+1 possible integer savings, since a matching in the product cannot use more than Hn edges. All M nonempty profiles up to an immaterial additive-one convention can be realized by trees. Hence Hn+1≥M for every separating fixed probe, which gives the matching lower bound.
