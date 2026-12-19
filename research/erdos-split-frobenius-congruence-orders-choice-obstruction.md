# A split Frobenius order with no commuting choice of lifts

[Littlewood’s split-order example](https://github.com/eliottcassidy2000/math/blob/25f875ec5d24e04c2be50999a7bdb86366c541a0/research/littlewood-graphic-bond-obstruction-all-finite-flat-frobenius-rings.md) has specified lifts that do not share a fixed rational coordinate. The underlying ring there nevertheless permits different, commuting choices. The following order admits a lift at every prime but **no possible commuting choice**. It has four rational coordinates and three exceptional primes, both minimal within the class below.

## Exact dictionary

On a finite coordinate set X, let P_p be a partition for each prime, with the discrete partition except at finitely many primes. Define the split order
```
R = { x in Z^X : x_i = x_j mod p whenever i,j lie in one P_p block }.
```
Any unital endomorphism extends to Q^X and is given by a function f:X→X, acting by pullback. It preserves R exactly when it sends every block of each P_q into a block of P_q. Necessity follows by assigning independent residue values to the q-blocks, then satisfying the constraints at other primes by CRT.

Such a map is a Frobenius lift at p exactly when f selects one representative inside each P_p block, in addition to preserving all the other partitions. Indeed the congruence modulo pZ^X forces f(i) to belong to the block of i. For i,j in a p-block, x_i^p=x_j^p mod p². Membership of ψ_p(x)−x^p in pR then requires x_(f(i))=x_(f(j)) mod p² for every x in R. If the coordinates f(i),f(j) differ, an indicator times the product of the finitely many constraint primes (including p once) violates that congruence. Conversely a representative strategy cancels the two selected coordinates exactly, so the p² requirement holds; checking the other partition constraints after division by p is immediate since p is invertible there. In particular every admissible lift in this model is already idempotent.

## Four coordinates, three primes, all choices forced

Take coordinates a,b,c,d and partitions
```
P_2: abc | d
P_3: abd | c
P_5: ac | bd
```
The 2-selector must send abc to a or b to preserve P_3 (d is fixed), and must send it to b to preserve P_5. Symmetrically the 3-selector sends abd to a and fixes c. The 5-selector must send ac to a (using P_3) and bd to b (using P_2). The resulting functions, in abcd order, are
```
f_2 = b b b d
f_3 = a a c a
f_5 = a b a b
```
Each preserves all the displayed partitions; at all other primes the identity works. Already f_2 f_3 is constant b and f_3 f_2 constant a. Thus the obstruction persists after allowing every possible choice of lifts. The rational projections exist but none is equivariant for both 2 and 3.

## Why fewer primes or coordinates do not suffice

With only two nondiscrete partitions P,Q, build their bipartite incidence graph, one vertex per block and one edge per original coordinate. In each connected component a P-selector that preserves Q must send all P-blocks to representatives incident to the *same* Q-block: two P-blocks sharing a Q-neighbor must choose the same Q-block, and this propagates. Such a selector exists iff the component has a Q-vertex meeting all its P-vertices. The reverse condition characterizes a Q-selector. If both exist, choose a universal vertex on each side, select the representatives along the corresponding star, and choose the same edge at their intersection. Both compositions then collapse the component to that edge, so the chosen lifts commute. This proves minimality in number of primes even with arbitrarily many coordinates.

On at most three coordinates the only partitions besides the discrete and universal ones have one block of size two and one singleton. Three distinct pair partitions cannot all have lifts: the two other partitions force opposite choices of representative in a size-two block. If at most two distinct pair partitions occur, use the two-partition construction, or one selector if there is only one type. Its common fixed coordinate (on any chosen component) can be used by the constant selectors for the universal partitions; copies of a partition can use the same selector. Discrete partitions use identity. This proves minimality in coordinate count.

The finite constraint system is another instance of the [named comparison principle](https://github.com/eliottcassidy2000/abstract-structures/blob/79197596f9638d0603f48ab1d87bd1d6c74fd0bf/abstract-concepts/gilbreath-clipped-overlap-rank-and-integer-toll.md): retaining test validity for each observer separately is not a compatibility law between them. It does not evade the finite-flat obstruction for cyclic bond units or construct an absolute shtuka.
