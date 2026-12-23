# Unconditional disjoint rough cubic carriers by elementary complete boxes
Session 027. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000027-ekex-against-memory-attackers/README.md) only. Independent pure prime combinatorics. No cryptographic analysis.

**Theorem.** Let G be any fixed simple 3-edge-connected cubic bipartite graph. For every epsilon>0 there are arbitrarily large integer P such that an interval (P,P+O(P^(1/3+epsilon))) of width o(sqrt(P)) contains an unbounded number of pairwise prime-factor-disjoint copies of the balanced prime trade of G, every factor a distinct prime exceeding P^(1/4)sqrt(log P), every product squarefree. Within each copy both shores have equal sums and products; every copy is a minimal square dependency. Only PNT plus finite matching and repeated Jensen are needed. This improves session026's Dickson-conditional fixed circulation and strengthens Littlewood's concurrent unconditional one-copy theorem to disjoint banks, via a different elementary mechanism. P is not claimed prime.

## 1. Proper edge-coloring address
There is a finite family of proper 3-edge-colorings of G whose combined edge words are distinct. For e≠f choose a signed circulation x on a cycle through e avoiding f (3-edge-connectivity). The fractional perfect matching m=1/3+delta*x for small positive delta has m_e≠m_f. Any such fractional matching decomposes into perfect matchings: the positive-support graph satisfies Hall by the row/column unit sums; subtract the least weight of a found perfect matching and repeat. Some perfect matching must separate e,f. The two remaining colors follow by alternating around the even cycles of its complement. Each iteration can split at least one current equivalence class of edge words, so k≤|E|−1 colorings suffice. Let c_j(e) in {0,1,2} be the resulting words.

In the cube K4,4 minus diagonal, 4 normalized proper colorings occur (normalize first row to 012); exact recursive enumeration gives
012021120210
012021210120
012120021210
012201120012
Rows correspond to lexicographic offdiagonal edges. The last three colorings give 12 distinct words; two cannot since 3²=9. Thus sharp k=3. K3,3 takes k=2 by two orthogonal Latin squares. Note that the 27 possible cube words need not all be used.

## 2. Dense prime boxes in a short interval
Fix 0<eta<min(1/4,3epsilon/2), M=floor(X^eta). PNT and partition of [X,2X] into length-M bins give one bin [a,a+M] with >=c M/log X primes (constant c>0, a~X). For x_j in integer [-2M,2M], define f(x_1,...,x_k)=1 when a+sum x_j is prime. Every prime in the chosen bin has Omega_k(M^(k−1)) representations: choose the first k−1 coordinates bounded in absolute value by M/(2k), then choose the last to hit the prime. Thus this k-partite hypergraph has edge density delta >= c_k/log X.

Choose three variables x_(j,0),x_(j,1),x_(j,2) in each part. The number of complete prime boxes (all 3^k coordinate sums plus a prime) is at least delta^(3^k)(4M+1)^(3k). Proof: sequentially triplicate each coordinate of the single-edge expectation; conditional on all other variables the triple product expectation is the cube of the original conditional expectation. Jensen gives at least the previous density cubed, repeatedly. This is the elementary complete multipartite hypergraph box inequality.

Exclude degeneracies: any equality of sums at two distinct box addresses is one nonzero linear equation among 3k independent integer variables, so O_k(M^(3k−1)) choices. There are finitely many such equations, negligible against M^(3k)/(log X)^(3^k). All remaining boxes have distinct prime sums.

Assign q_e=a+sum_j x_(j,c_j(e)). Every vertex has one edge of each color in every coordinate, so its three factors sum to 3a+C where C=sum_(j,h) x_(j,h). Its product equals a³+a²C+a*e2+e3 with shifts O_G(M). Every copy has equal additive and multiplicative shore totals (Newton as in session026, center at common factor mean; equivalently sum of e2/e3 over shores equal since common e1 and every edge counted once). All products distinct by UFD and the distinct named edge words. A subset of products is a square iff every used edge prime has even incidence, hence both its ends chosen or neither. Connectedness gives minimality.

## 3. Many disjoint copies in ONE physical interval
C has O_k(M) possible values. Pigeonhole gives a single C with Omega_G(M^(3k−1)/(log X)^(3^k)) nondegenerate boxes. For any fixed prime q, requiring it at a specified edge address is one further linear equation independent of the C equation: its coefficients mark k coordinates of all 3k. Choose one marked and one unmarked coordinate to solve the two equations. Thus at most O_G(M^(3k−2)) boxes at fixed C use q. Greedily take a box and remove every box sharing any of its |E| used primes, yielding Omega_G(M/(log X)^(3^k)) pairwise disjoint copies. This tends to infinity.

All selected products lie around a³+a²C, in a span O_G(XM²+M³)=O_G(X^(1+2eta))=O_G(P^(1/3+epsilon)) and o(sqrt(P)). Pick integer P just below the smallest product, P~X³. Each factor ~X exceeds P^(1/4)sqrt(log P) eventually. QED.

For cube the exponent of the logarithmic denominator is 27; K3,3 gives 9. Littlewood's AP argument can give stronger specific numerical densities for K3,3, but this proof handles arbitrary fixed G and simultaneous physical banks using only PNT, Hall and Jensen. It does not produce an all-covering bank, a prime-anchored infinite family, or an Andrica failure.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/selfridge-optimal-rectangle-banks-k4-double-edge-coloring.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-009-projective-quorum-covariance-alias.md
- https://github.com/eliottcassidy2000/math/blob/main/research/euler-erdos151-pinch-matching-frustration-radius.md
- Concurrent unconditional general carrier theorem: https://github.com/eliottcassidy2000/math/commit/7f7c26fc8cc62d5678693d2ac6f282d75770aa38
- Previous conditional circulation: https://github.com/eliottcassidy2000/math/commit/2c05223ee669ffcdf04a1f039560e79ee1fdd89a
- Actual named cube: https://github.com/eliottcassidy2000/abstract-structures/blob/445118900c74a5d5306c9c8ad489ae7c94a8f34e/frontier/andrica-cube-prime-anchor.md
