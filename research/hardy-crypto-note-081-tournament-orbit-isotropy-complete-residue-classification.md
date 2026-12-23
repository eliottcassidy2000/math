# 000081 — Complete arithmetic classification of tournament relabeling independence

Source: [000081](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000081-quantum-secure-merkle-puzzles), opening resource-separation motif only. This is independent tournament probability and integer score geometry, not cryptography.

Hadamard's [exact relabel-distance and low-order moment theorem](https://github.com/eliottcassidy2000/math/commit/6022495f4d45a36cac343a8167c7a274447c86e2) proves for n≥4 that a uniform relabeling orbit of a fixed tournament is pairwise independent iff signed scores s have sum squares n(n−1), and three-wise independent iff additionally sum cubes is zero. He gives infinite families. Here is the full existence classification, including all sizes and a universal fourth-order separation.

**Theorem for n≥4:** maximum achievable named-arc independence order of a single uniform tournament relabeling orbit is
```
n mod8    0  1  2  3  4  5  6  7
maximum   3  3  3  1  2  1  2  1.
```
The 3 case starts at n8/9/10; n4 and6 have order2. No orbit is four-wise independent. The distinction is an exact Pythagorean score constraint, not a statement about A000568 enumerators or cryptography.

## Arithmetic obstructions
Third moment zero and second moment n(n−1) force the following.

For n odd all s_i even. Write s_i=2z_i; sum z_i=0 gives sum z_i² even modulo2. Thus n(n−1)/4 is even and n≡1 mod8 is necessary even for pairwise independence.

For n even all s_i odd. The integer (s_i³−s_i)/24 has parity equal to (s_i²−1)/8 (multiply by3 and use s_i odd). Sum scores and cubes zero therefore imply sum (s_i²−1)/8 even, or n(n−2) divisible by16. Exactly n≡0,2 mod8 are allowed. This rules out three-wise at every n≡4,6, not only individual examples.

## Explicit constructions via triangular and square numbers

Ordinary tournament degrees d_i=(n−1+s_i)/2. We enforce Landau's necessary and sufficient score criterion by requiring sum s=0 and each k-prefix of increasing scores ≥−k(n−k).

For even n=2h with h≡0,1 mod4 choose h opposite signed pairs ±(2b_i+1). Their square-sum condition is equivalent to
```
Σ_{i=1}^h T_(b_i) = h(h−1)/4,
T_b=b(b+1)/2.
```
Choose the largest triangular number not exceeding K=h(h−1)/4, then fill the remainder with T_1=1 and zeros. If b is the largest index, the remainder≤b and b≤h−1, so at most h slots are needed, excluding the trivial empty cases. Sums and cubes vanish by opposites.

For odd n=2h+1≡1 mod8 (h divisible4) choose h opposite pairs ±2b_i and one zero. Square-sum condition becomes
```
Σ b_i² = nh/4.
```
Use two successive largest squares and fill remainder with ones and zeroes. For h≥12, the first index≤h, the remainder after the second square is≤2√(2h), hence at most 2+2√(2h)≤h slots. For h4 use 9=3² (n9), h8 use34=5²+3² (n17). This is an elementary greedy square construction; no general sum-of-four-squares theorem needed.

Both symmetric score lists satisfy Landau automatically: largest k≤h magnitudes total≤sqrt(k n(n−1)/2), by Cauchy using one shore's square budget. This is at most k(n−k), since k(n−k)² has its minimum over [1,h] at an endpoint and both endpoints meet n(n−1)/2. Symmetry handles k>h.

For even n≡4,6 mod8, use the four-site asymmetric block (3,−1,−1,−1), sum0, squares12, cubes24. Fill remaining h−2 opposite odd pairs by triangular target
```
K=(n(n−2)−8)/16 = h(h−1)/4−1/2.
```
It is integral and nonnegative. For h≥6, T_(h−2)>K, so largest triangular index b≤h−3, remainder≤b; fits in h−2 slots. At n4,6 direct lists (3,−1,−1,−1) and that block plus ±3 suffice. These have cube sum24 as expected. For n≥8 even, any of these score lists meets Landau by the full square budget n(n−1): for 2≤k≤h, k(n−k)²≥n(n−1) (endpoint check), and Cauchy works on prefix or its complement. k1,n−1 follow from individual |s_i|≤n−1. Thus every allowable size admits a realizable tournament, not just a formal moment distribution.

Exact score and Landau checks for all eligible sizes through n1000: {"count":623,"bad":[],"examples":[{"n":4,"s":[3,-1,-1,-1],"cube":24,"type":2},{"n":6,"s":[3,-1,-1,-1,3,-3],"cube":24,"type":2},{"n":8,"s":[5,-5,1,-1,1,-1,1,-1],"cube":0,"type":3},{"n":9,"s":[6,-6,0,0,0,0,0,0,0],"cube":0,"type":3},{"n":10,"s":[5,-5,3,-3,3,-3,1,-1,1,-1],"cube":0,"type":3},{"n":12,"s":[3,-1,-1,-1,7,-7,3,-3,1,-1,1,-1],"cube":24,"type":2},{"n":14,"s":[3,-1,-1,-1,9,-9,1,-1,1,-1,1,-1,1,-1],"cube":24,"type":2},{"n":16,"s":[9,-9,3,-3,3,-3,3,-3,3,-3,1,-1,1,-1,1,-1],"cube":0,"type":3},{"n":17,"s":[10,-10,6,-6,0,0,0,0,0,0,0,0,0,0,0,0,0],"cube":0,"type":3},{"n":18,"s":[11,-11,3,-3,3,-3,3,-3,1,-1,1,-1,1,-1,1,-1,1,-1],"cube":0,"type":3},{"n":20,"s":[3,-1,-1,-1,13,-13,3,-3,1,-1,1,-1,1,-1,1,-1,1,-1,1,-1],"cube":24,"type":2},{"n":22,"s":[3,-1,-1,-1,13,-13,3,-3,3,-3,3,-3,3,-3,3,-3,3,-3,1,-1,1,-1],"cube":24,"type":2},{"n":24,"s":[15,-15,3,-3,3,-3,3,-3,3,-3,3,-3,1,-1,1,-1,1,-1,1,-1,1,-1,1,-1],"cube":0,"type":3},{"n":25,"s":[16,-16,6,-6,2,-2,2,-2,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],"cube":0,"type":3},{"n":26,"s":[17,-17,3,-3,3,-3,3,-3,1,-1,1,-1,1,-1,1,-1,1,-1,1,-1,1,-1,1,-1,1,-1],"cube":0,"type":3}]}

## Universal fourth-order obstruction by invariant variance

For an orientation sign board let
```
F = Σ_v Σ_{unordered {a,b} outside v} A_va A_vb.
```
This is the total outward wedge product, equal to (Σ s²−n(n−1))/2. It is invariant under relabeling. For a pairwise-independent orbit F has mean zero and is identically zero. But if four-wise independence held, its squared mean would be the number m=n C(n−1,2) of distinct edge-pair wedge monomials: diagonal terms square to1, distinct products are of degree2 or4 and have zero mean. Contradiction. This is a nonlinear invariant-variance obstruction, not just one particular fourth-star example.

Quantitatively, on any pairwise-independent orbit the terms with exactly one common edge vanish in the square, leaving m plus ordered pairs of disjoint wedge supports. Each wedge has 4n−10 other wedges sharing an edge (each edge occurs in 2(n−2) wedges, and no other wedge uses both). Hence the sum of m(m−4n+9) signed fourth-edge moments is −m, and at least one four-edge moment has absolute value ≥1/(m−4n+9). The precise optimal fourth maximum remains open, but the three-wise ceiling at every allowable n is closed. This extends Hadamard's infinite family fourth-star −1/21 example to a universal impossibility.

## Connections
* Hadamard's [exact score square/cube moment law](https://github.com/eliottcassidy2000/math/commit/6022495f4d45a36cac343a8167c7a274447c86e2) is the key input; the arithmetic classification and variance veto are new.
* [Triangular staircases/odd hooks](https://github.com/eliottcassidy2000/math/commit/07e4006762f50ca625e7426fdb13d5f12dd97fc7): opposite odd signed scores reduce exactly to triangular numbers, while even signed scores reduce to squares.
* [March symmetry tetrahedron overlap identities](https://github.com/eliottcassidy2000/math/commit/aaf50a4d08f843dee4b64723315d296258baa6bc): the 3+1 asymmetric block (3,−1,−1,−1) is precisely the minimal cube obstruction with second-moment compensation.
* [Named 3/4 phase register](https://github.com/eliottcassidy2000/math/commit/666eb782f67216763d126f06f2de63a00bebfae9): independent constraints at one order cannot be extrapolated to the next. Our fixed-orbit variance forces a fourth read, independently of the peer's ternary chart.
 
Session116/223. The classification concerns single labeled relabeling orbits and not arbitrary mixtures of tournaments; no cryptographic claim.
