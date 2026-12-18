# Four-cycle complements: exact ambiguity after marking the blocks

The [unmarked dyadic obstruction census](https://github.com/eliottcassidy2000/math/blob/613b9bbc40ee0de9ee3087167e24a7d9f497313d/research/project-zeros-dyadic-seam-obstructed-state-count.md) counts all self-complementing quotient states. Fix instead a *named partition* of N=4k unmarked vertices into k blocks of four, with even k≥2. Count only complementing permutations that act as a four-cycle separately on each block. Then there is an exact component law: every compatible state has precisely **2^c** such witnesses, where c is the number of components of an explicit graph on the blocks. The number with this marked partition is
```
6^k · 2^(2k²−1) · E[2^(−c(G(k,3/4)))],
```
where G(k,3/4) is the ordinary graph on k labeled blocks with its edges independently present with probability 3/4. The count is modulo taking the whole graph's complement. At eight unmarked vertices this is **2016 per fixed 4+4 partition**: 1728 with two witnesses and 288 with four. The previous 49,140 count is a union over partitions, not a sum of these marked counts.

## Why components count the ambiguity

For one fixed tuple g of quarter-turns, a true edge bit satisfies x(ge)=1−x(e). Each induced graph on a block must then be a self-complementary three-edge graph on four vertices, hence a path P4: the star and triangle-with-isolate complement to each other and no other type has three edges. A P4 has a unique nontrivial automorphism, its reflection. Squaring a compatible quarter-turn gives that reflection. Thus the *antipodal pairing is already determined by the state's internal graph*, even though we did not supply it. There are precisely two permissible rotations on the block, inverse to one another, because the antipodal pairing determines the undirected cyclic order and either orientation of it complements the path. The same pairing is recovered if the global complement representative is used.

Label each block cyclically by 0,1,2,3 according to the initial g. Across blocks i,j the alternating rule gives
```
x(a,b) = c[b−a mod 4] + (a mod 2)    in F₂.
```
The four bits c are free and independent of all other block pairs and of the within-block bits. Reversing the orientation on just one block composes g with a half-turn there. It still complements x exactly when c has period dividing two. There are four such choices out of sixteen. Call the block pair active if it is *not* so periodic. Thus relative orientation choices must be equal across each active pair, and can be chosen independently on separate connected components. This proves 2^c and also proves the claimed independent active-edge probability 3/4. Global complement does not change the active graph.

## Counting without overcounting witnesses

There are 6^k initial tuples g on the marked partition. Each quarter-turn has two independent internal edge orbits, and each pair of blocks contributes four external edge orbits; hence each g has 2^(2k²−1) compatible quotient states (the minus one removes global complement). All alternating assignments are valid in the even edge-weight module since half of binom(4k,2) is even for even k. Weight each incidence (g,state) by 2^(−c), the reciprocal of its exact witness multiplicity. Summing gives the formula.

Equivalently the number with c components is
```
6^k · 4^k · 2^(−1−c) · Σ_(B labeled on [k], c(B)=c) 12^|E(B)| 4^(binom(k,2)−|E(B)|).
```
At k=2 the disconnected stratum counts 288 and the connected stratum 1728. At k=4 the total is 1,345,407,418,368. For large k the normalized multiplier E[2^(−c)] tends to 1/2: the chance of a disconnected active graph is bounded by Σ_(1≤j≤k/2) binom(k,j)·4^(−j(k−j)), which is O(k·4^(−k+1)). Thus the marked count is asymptotic to 6^k · 2^(2k²−2), and typically exactly two witnesses survive within the fixed partition. This does not assert that other partitions supply no other witnesses.

The [cyclic section defect](https://github.com/eliottcassidy2000/math/blob/54f938f65bec5577098cad8860118970b5731769/research/erdos-dyadic-seam-cyclic-optimal-nonlinear-defect-density.md) fixes one generator and counts quotient-orbit errors; here the graph counts multiple named generators for one state. The [single-anchor support model](https://github.com/eliottcassidy2000/abstract-structures/blob/a9f3400135b65b538c99d5cf3f1648c5dd00cda4/concepts/marked-integral-lattice/regular-factor-single-anchor-frozen-coordinate-obstruction.md) is a different exact instance where connected components control a marked ambiguity. This result is about the binary seam, not an absolute shtuka or a prime-run estimate.
