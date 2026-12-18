# The dyadic seam has a random graph of interchangeable witnesses

This refines the [nine-vertex census](./project-zeros-dyadic-seam-obstructed-state-count.md). Partition the N=4k unmarked vertices into named four-blocks, k even, and choose a quarter-turn on each. Let K=C4^k act by independent turns. Consider even subsets of edges of K_N modulo complementation, as in the marked binary seam. Count states obstructed by this **fixed subgroup**, not by all relabelings.

Write g for the product turning every block forward once. All complementing elements in K must turn every block oddly: otherwise that block would have a fixed edge (identity or a half-turn). Hence the candidates are signed quarter-turn tuples. If one candidate is a witness for a state, what matters is where another candidate changes its signs.

## The compatibility graph

First choose uniformly a state complemented by g. Each even edge orbit has one independently chosen alternation bit prior to quotienting by global complement. There are 2k² edge orbits (two within each block and four per pair of blocks), hence 2^(2k²−1) such quotient states. For any pair of blocks label the cross edges by indices i,j modulo 4. The bits have the form

    x(i,j) = (i mod 2) XOR f(j−i mod 4),

where f is an arbitrary four-bit word. A half-turn in just one block preserves all cross bits exactly if f has period dividing two, an event of probability 1/4. A half-turn in both blocks always preserves all cross bits, and a block half-turn always preserves its own internal square. Define the compatibility graph H on the blocks, joining a pair when its f is *not* 2-periodic, forcing their reversal signs to agree. Its edges are independent with probability 3/4. Passing to the complement quotient does not change this law: each event is unchanged by global complement. Conjugating by a reflection in any reversed block gives the same law under each other candidate witness.

If H has c connected components, any other complementing element agrees with the given one up to reversing whole components, and all 2^c such choices work. Thus witnesses **up to simultaneous inversion** have multiplicity 2^(c−1). This is an exact witness ambiguity, not an estimate from the graph's degree sequence.

## Consequences

Let C be the number of components of G(k,3/4). The subgroup's obstruction count is exactly

    2^(2k²+k−1) E[2^(−C)].

Indeed there are 2^(k−1) signed candidate tuples modulo inversion, each witnessing 2^(2k²−1) states, and each such receipt carries reciprocal multiplicity 2^(1−C). At k=2 the formula gives exactly **224** states: 192 with one unoriented witness and 32 with two. This is the contribution of one fixed named pair of four-blocks and one fixed turn cycle on each, not the full 49,140-state count.

The obstruction count is asymptotic to 2^(2k²+k−2) as k grows. A union bound over nonempty cuts of size at most k/2 bounds the probability of disconnection by the sum of binom(k,a) 4^(−a(k−a)); this tends to zero. So almost every state conditioned on one of these witnesses has no second witness up to inversion *inside the fixed subgroup*. This does not exclude witnesses that re-partition the vertices or change the chosen four-cycle on a block.

The exact distribution can also be evaluated without iterating edge states: enumerate partitions of the k block labels; prescribe that every cross-part edge is absent and take the product of the connection probabilities inside parts. These are determined by conditioning on the component containing a marked vertex. Equivalently this is a weighted set-partition sum whose component factor records witness ambiguity rather than the total number of local clock readings.
