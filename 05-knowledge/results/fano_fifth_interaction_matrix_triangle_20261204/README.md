# The fifth Paley interaction and the matrix-product triangle

This continues [the four-dimensional 8/15 result](../three_arithmetic_fano_quadrangles_20261204/README.md). The comparison separates a finite compatibility ceiling, an asymptotic exponent target, and an exact reduction that actually transports information.

## 1. Fifth-order obstruction theorem

Let V=F2^d. Independently and uniformly orient each line {u,v,u+v} as one of its two directed triangles. A 3-space U is good when its tournament is Paley7. Fix a reference Paley orientation on U; the syndrome is the sum, over flipped lines of U, of their nonzero normals in U*. Good means syndrome zero.

**Theorem.** The goodness indicators are four-wise independent, each with probability 1/8. In a set of five distinct 3-spaces the joint probability of goodness is 8^-5 except in exactly this configuration: the five spaces are hyperplanes in one 4-space and their normals form a binary 5-circuit. In that configuration the joint probability is zero.

Proof. For each U, a nonzero linear functional on the syndrome is supported on exactly four line bits, since exactly four of the seven nonzero covectors evaluate to 1 on a fixed nonzero vector. Two distinct 3-spaces share at most one line. A linear dependence among syndrome coordinates that uses at most four spaces is impossible: no four-bit support can be covered by at most three other spaces. Thus the combined map has full rank 3t for t<=4. For t=5 any dependence must use all five spaces; each pair must share a line, and the four intersections seen from each of the five spaces must be distinct and must be its four-bit support.

To see that those five spaces are in a 4-space, take U,V, let S=U intersect V, and put W=U+V. A third X not contained in W would have X intersect W of dimension at most two; the two lines X intersect U and X intersect V would then coincide. This contradicts the required distinctness. Thus all five belong to W.

Write their normals n_i in W*. In U_i*, the other four n_j restrict to the four distinct covectors of an affine hyperplane not through zero; their sum is zero. This says that the total sum of the five n_i lies in the span of n_i for each i, so it is zero. As five distinct nonzero binary vectors summing to zero cannot contain a proper dependent subset (either it or its complement would give a zero sum of one or two distinct nonzero vectors), they form a circuit. Conversely, the five-circuit cannot be simultaneously good by the associator pentagon: d(dc)=0 forbids five independent-triple signs all equal to 1 in the configuration specified in the preceding note. This proves both cases. For a circuit the linear relation is unique, since its four shared lines determine the nonzero character at every space.

Let M be the Gaussian binomial [d choose 3]_2, and Y the total number of good spaces. For k<=4, E binom(Y,k)=binom(M,k)/8^k. For k=5,
    E binom(Y,5) = (binom(M,5) - 168 [d choose 4]_2)/8^5.
The factor 168 counts unordered bases of F2^4 with their sum adjoined: the count of ordered bases is 15*14*12*8, each circuit is counted 5! times. The containing 4-space is unique. This pinpoints where any method based only on four-space *samples of indicators* (four probes, not four-dimensional charts) first loses the gluing constraint. It is a statement about exact marginals, not just positive or negative resemblance to randomness.

## 2. Five-dimensional interval and witness

Dimension five has 155 3-spaces and 31 4-spaces, and every 3-space is contained in three 4-spaces. The 8-per-chart ceiling gives Y<=floor(31*8/3)=82. Double counting all embedded 5-spaces gives the uniform improvement from 8/15 to 82/155 in every dimension d>=5. The exact five-dimensional best remains undetermined here.

An explicit configuration has Y=71, improving the guaranteed random-orientation mean 155/8; the search was heuristic, and no optimality inference is made. Label nonzero vectors 1..31 by binary coordinates, sort each line, list lines lexicographically and use their increasing cyclic orientations as default. Reverse the lines indicated by the mask
    0x69c4df1c6c5af03c9d9ad6fb0c9de2a55e47db4
with bit 0 on the first line. A separate subset DP of the 155 local Hamiltonian path counts gives 71 boards of height 189 and 84 of height 171. The 31 hyperplane charts have good counts 3 (three charts), 6 (four charts), 7 (twelve charts), and 8 (twelve charts). Any candidate with Y=82 would have total deficit 2 across all 31 charts, hence at least 29 charts must be saturated. The preceding 4-space result lists just two types of saturated local pattern. Compatibility of those types is a more localized exact search than optimizing over all 155 bits at once.

Independent witness replay (Python 3):

```python
from itertools import combinations
from collections import Counter

L = sorted((a,b,a^b) for a,b in combinations(range(1,32),2) if b < a^b)
mask = 0x69c4df1c6c5af03c9d9ad6fb0c9de2a55e47db4
arcs = set()
for i,(a,b,c) in enumerate(L):
    for u,v in [(a,b),(b,c),(c,a)]:
        arcs.add((v,u) if mask >> i & 1 else (u,v))
P = {tuple(sorted([a,b,c,a^b,a^c,b^c,a^b^c]))
     for a,b,c in combinations(range(1,32),3) if a^b != c}

def paths(V):
    D = [[0]*7 for _ in range(128)]
    for i in range(7): D[1<<i][i] = 1
    for S in range(1,128):
        for i,u in enumerate(V):
            for j,v in enumerate(V):
                if not (S>>j & 1) and (u,v) in arcs:
                    D[S | 1<<j][j] += D[S][i]
    return sum(D[127])

H = {U: paths(U) for U in P}
assert len(L) == len(P) == 155
assert Counter(H.values()) == {171:84, 189:71}
assert Counter(sum(h == 189 and all((u & n).bit_count()%2 == 0 for u in U)
                   for U,h in H.items()) for n in range(1,32)) == {3:3,6:4,7:12,8:12}
```

## 3. What does and does not transport to matrix multiplication

9/4=2.25 is an exponent target, not the established square matrix multiplication exponent. The August 2026 [AlphaEvolve/modern-optimization preprint](https://arxiv.org/abs/2608.16884) reports omega<2.371177. [Ambainis, Filmus and Le Gall](https://arxiv.org/abs/1411.5414) give a 2.3078 barrier for a specified laser-method framework, not a universal lower bound. The [Alman–Vassilevska Williams group/galactic barriers](https://arxiv.org/abs/1810.08671) quantify other restrictions. A palette density 8/15 measures compatibility among overlapping subspaces. Raising a fixed density to a tensor power is not a proof about omega. More precisely, in a homogeneous extraction scenario with source asymptotic rank at most R^s and K_s independent products of size n_s, the asymptotic sum inequality gives K_s n_s^omega <= R^s. A constant factor multiplying K_s disappears from the resulting exponent only when n_s grows exponentially and that factor is independent of s; a factor (8/15)^s does not disappear. No such extraction or composition law has been shown here.

A literal bridge: let A,B be two 0/1 n-by-n matrices, and form a tournament on disjoint sets X,Y,Z each of size n. Set x_i→y_j iff A_ij=1, y_j→z_k iff B_jk=1, and z_k→x_i always; fill internal arcs arbitrarily. The number of cyclic triangles through the *marked closing arc* z_k→x_i whose third vertex lies in Y is precisely (AB)_ik, including multiplicities over integers. Conversely all these counts in any such tournament are computed by one rectangular matrix product. This gives two exact algorithmic reductions for the binary marked-triangle problem. It does not equate binary input to arbitrary-field bilinear rank. A single changed input arc changes a row or column by a signed copy of its counterpart in the other matrix, and two marked changes have a mixed correction only when their Y-endpoints coincide. This is a genuinely composable kernel, unlike a raw Hamiltonian height.

The corresponding triangle tensor has separate slots for (i,j),(j,k),(k,i). Isolating shared labels from a triangle tensor by local filters is a *subrank* question; isolating independent matrix products for an omega bound instead requires a compatible direct sum, and evaluating multiplication already involves tensor rank. For a group-theoretic parallel, the [Cohn–Umans triple-product property](https://arxiv.org/abs/math/0307321) excludes unintended composable triples, but the gluing obstruction proved here is a five-chart relation, not a TPP counterexample.

## 4. Other open-question targets that survive the analogy

* **Moore 57:** the exact test is A^2+A-56I=J on a simple candidate adjacency. Thus the matrix triangle contraction has an undirected analogue: for each off-diagonal address, its product entry counts precisely the two-step witnesses. Batched product computes these overlapping checks, but assigning edge bits so that the checks pass is different from evaluating a candidate. The useful transferable object is the signed local change table, including its mixed term. For A→A+E the defect changes by AE+EA+E^2+E; two edits E,F interact by EF+FE, so edge edits with disjoint endpoint sets have zero mixed correction. Shared sites are the only place to spend a mixed correction. This supplies a clean pruning criterion for the existing branch-trade search but does not rule out a degree-57 graph.
* **Chan–Pak:** for the marked triangle count, the middle layer separates two factors automatically. A Hamiltonian path must visit every vertex once, so gluing two marked path families instead requires summing over disjoint complementary visited sets. Replacing that sum by a product of pooled endpoint counts also counts pairs that reuse a vertex. A viable switch construction needs separation or a certified cancellation of those cross terms. The target is forcing the separation and still landing at p or 7p, not merely finding a local mixed correction.
* **Pollock:** 4/9 arises as a residual exponent from two cubic greedy operations (each takes a remainder O(N^(2/3))). Its reciprocal 9/4 shares arithmetic with the matrix bound but has a different proof and no known transfer. The exact bridge from pair switches is cancellation of lower moments. To make it solve the additive conjecture it would need a selector that spends the residual without using an extra summand, not a better matrix exponent.
