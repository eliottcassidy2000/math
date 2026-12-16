# What a topological Collatz model must retain: sharp loss on parity cylinders

Use the shortcut map T(n)=n/2 on even n and (3n+1)/2 on odd n. This is a bound on descent certificates, not a proof of Collatz. It continues the [marked complement-nerve tournament construction](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/hadamard_horned_sphere_metagraph_20261213.md): that construction can keep two different marked histories inside exactly the same strong tournament. The question here is what is possible when the history is *only* a finite congruence read, or when it is continuous in the inverse limit of the dyadic reads.

## 1. Sharp quantitative obstruction

In the parity chart Q(n)=(T^i(n) mod 2)_{i≥0}, T is the left shift S. See [Bernstein–Lagarias, The 3x+1 Conjugacy Map](https://websites.umich.edu/~lagarias/doc/bernstein.pdf#page=1). Directly, a prescribed length-k itinerary is exactly one residue class mod 2^k: on each length-k cylinder, T^k is affine with slope 3^w/2^k, so adding 2^k flips the next parity. Every cylinder thus contains arbitrarily large positive integers.

Let F be a continuous real potential on binary sequences, and prescribe bounds ω_k≥0, tending to zero, on its oscillation inside every common length-k cylinder (k=0 may be omitted, or ω_0 set to infinity). Suppose on positive-integer edges, apart from finitely many sources, F(Sx)−F(x)≤ε with ε≥0. Then
```
osc F ≤ A := inf_{k≥0} (kε + ω_k).
```
Indeed continuity extends the edge inequality from the dense permitted source set. Take an address minimizing F and paste its first k bits in front of an address maximizing F. The pasted point has potential within ω_k of the minimum. Its k-th shift is the maximizer. Sum the k edge inequalities. This works for each k. Equivalently, one can approximate the pasted address and its image with positive-integer orbits above any fixed finite exceptional set.

The bound is exact: define a_j=min(ε,max(0,A−jε)) for j≥0 and F(x)=Σ a_j x_j. If ε=0, take F=0. Otherwise the nonnegative decreasing coefficients sum to A, and the tail from k is max(0,A−kε)≤ω_k. The shift increases this F by at most a_0, since
```
F(Sx)−F(x) = −a_0 x_0 + Σ_{j≥1}(a_{j−1}−a_j)x_j ≤ a_0 ≤ ε.
```
The extrema are the all-zero and all-one sequences (positive integers approximate each to arbitrary depth). For k-bit-only readers the exact maximum range is kε, achieved by ε times parity popcount. For a dyadic L-Lipschitz reader take ω_k=L2^{-k}; the same formula is sharp. In particular an exact continuous nonincrease is constant, even if it is imposed only away from the known cycle. A coordinate change, wild embedding, or exotic smoothing cannot evade this **if its proposed real-valued certificate still pulls back continuously to the dyadic chart**. This does not rule out a finer arithmetic topology or a certificate that keeps height.

## 2. Fixed odd tables do not give a hidden order on the recurrent part

For modulus 2^h m with m odd, form the directed graph of *every actual positive-integer edge* reduced at both ends. Identify a vertex by the first h parity bits and its residue mod m. One shifts those bits and appends a freely chosen new bit, and applies one of the two affine maps E(x)=x/2 and O(x)=(3x+1)/2 to the odd residue according to the departing bit. All such finite paths are realizable with one positive seed: prescribe the entire finite parity word and the initial residue mod m by CRT.

When 3∤m, both odd-residue maps are permutations. The generated semigroup is a group since inverses are positive powers. O∘E and E∘O have the same invertible slope and constant terms 1/2 and 1/4. The composite (O∘E)∘(E∘O)^{-1} is translation by 1/4, which generates all additive residues. To get from an arbitrary vertex to any other, consume the compulsory initial h bits, steer the m residue using this group, and append the desired target buffer. Thus the whole graph is strongly connected; its reachability topology is indiscrete, and any real potential nonincreasing on all edges is constant.

For m=3^a m' with a≥1 and gcd(3,m')=1, the vertices with unit residue mod 3 form a single terminal strongly connected component. To see access to any target unit from *any* vertex, first consume the h bits. Reserve a final suffix of a odd steps, then j even steps: the a odd steps send all residues to −1 mod 3^a, and choose j so that E^j(−1) is the desired unit mod 3^a. Here 2 generates the units mod 3^a: it has order 2 mod 3 and v_3(4^{3^b}−1)=b+1 by cubing. Before this reserved suffix, use the 3-coprime steering on m' to reach the suffix's inverse image of the desired residue mod m'. Finally append the target h-bit buffer. Neither E nor O takes a mod-3 unit to a nonunit. Outside that terminal component a closed path can only use even steps, hence its buffer is all zero and its residues follow cycles of E. Every other nonunit vertex is transient: its buffer forces an odd step within h. The nonunit cycles have exits to the unit component, but no return. Thus every fixed odd-address table can at best expose these extra one-way gates, not order the internal recurrent component. Exact lifted carries and first-hit marks are different data from this finite congruence graph.

## 3. The three integer pairs, with separate clocks

| seeds, in order | first common vertex | steps from the seeds to it | first strict drops (step, value) |
| --- | ---: | --- | --- |
| 3, 4 | 4 | 3, 0 | (4,2), (1,2) |
| 10, 11 | 10 | 0, 5 | (1,5), (5,10) |
| 31, 32 | 8 | 64, 2 | (56,23), (1,16) |

For all k≥1, 2^k−1 and 2^k maximize parity contrast in the first k reads. Their k-th images are 3^k−1 and 1, respectively; that follows by multiplying the odd rail's shifted coordinate n+1 by 3/2. Thus (3,4) and (31,32) are the same contrast experiment at k=2 and k=5, but this does not determine their meeting times. The pair (10,11) runs in the other order: the larger seed reaches the smaller after five steps. The literal adjacent-seed table is also distinct from the [sharp length-31/32 cutoff for two marked reverse square joins](https://github.com/eliottcassidy2000/math/blob/e026677577df820215da51e614039cf0817ca/research/ramanujan-collatz-two-fresh-square-joins-sharp-horizon-32.md), where the square witnesses and shared seed must travel with the reverse tapes.

The better use of [Alexander's example](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/) is to look for extra *marked inclusions* that distinguish recurrence from escape, as the tournament complement construction distinguishes the survival of a named loop even when the reachability view is identical. The obstruction above prices the entire parity-only view; to go further, retain an Archimedean carry, the positive-integer locus, or some other mark not continuous in that chart. A mark alone is not yet a descent certificate.
