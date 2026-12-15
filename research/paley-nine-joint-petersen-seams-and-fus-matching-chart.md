# Joint Petersen seams and the balanced divisor matching chart

In the [nine-clock exchange model](https://github.com/eliottcassidy2000/math/blob/0d8544b5afd1590091fe17849e9db764a984969a/research/paley-nine-duad-exchange-six-petersens-and-final-spheres.md) a uniform minimal marked repair is a uniform spanning tree T of KG(6,2). Let X_i count tree edges crossing the cut from the five duads containing i. The [one-cut law](https://github.com/eliottcassidy2000/math/blob/b4d85904c04a86c0383df564c07480efe31b8291/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) does not determine the following joint identities.

## Two simultaneous cuts

For distinct i,j, mark a={i,j}. The core C consists of the six duads avoiding both i and j. Its induced graph is a matching of three edges. Let M count missing core edges, B count tree edges between the exclusive i and j wings (excluding a), and D be the degree of a in T. Then exactly
```
X_i + X_j = 12 + M + B + (D−1).
```
Indeed, each Petersen complement has X_i−4 or X_j−4 components. Their forest intersection has 3+M components. Their union is the forest obtained by deleting a and the B cross-wing edges, hence has D+B components. Add their Euler characteristics. Every defect is nonnegative. In particular no two of the six Petersen complements can be connected in the same tree; the probability that some complement is connected is exactly 6(2/3)^4(2/5)^5. Also sum_i X_i=56 because each tree edge uses four symbols. Exchangeability therefore gives correlation −1/5. The structural cut identity explains more than covariance.

For a fixed pair i,j there are exactly **419,904** trees with X_i=X_j=6. Equality in the displayed identity forces all three core edges, no cross-wing edge, and a leaf a with six possible attachments. Contract the three core edges and discard a. Each of the eight wing vertices has exactly one neighbor in each contracted core vertex: of the two disjoint pairs in any core edge, precisely one avoids the wing's label among the other four symbols. The resulting graph is K_(3,8). Its bipartite Prüfer code has two independent slots taking values on the eight-vertex side; this follows as well from the bipartite tree generating polynomial, with degree minus one exponents. Each four-vertex wing has total degree 4 plus its slot count. The two cut sizes are both six exactly when each wing gets one slot. There are 3^7·8² bipartite trees, half qualify, and the leaf adds the factor 6. The one-cut variance is 4(1/3)(2/3)+5(3/5)(2/5)=94/45, so the covariance is −94/225.

## A complete conditional law

Condition on X_i=5. The five deleted vertices are leaves, their attachments are independent and uniform among six neighbors, and the internal tree is independent uniform Petersen.
For any other cut j, the leaf ij contributes one crossing, and each of the other four leaves contributes independently with probability one half. Internally, all nine Petersen tree edges cross the j cut except the chosen edges of the three-edge core matching. For the Petersen adjacency A, the Laplacian inverse on constant-orthogonal vectors is (4I+A)/10, by its nonconstant eigenvalues 1 and −2. On those three matching incidence vectors, there are no cross adjacencies, so the transfer-current matrix is diagonal with all entries 3/5. Their indicators are independent by the [transfer-current theorem](https://www2.math.upenn.edu/~pemantle/papers/burton.pdf). Thus
```
X_j | X_i=5  =  7 + Bin(3,2/5) + Bin(4,1/2)
```
with independent terms. If a marked tetrahedron lies outside the connected Petersen chart, its degree is one. If inside, the internal degree law is 1+Bin(2,2/5): the star's transfer-current matrix has constant diagonal 3/5, equal off-diagonals by vertex-stabilizer symmetry, and eigenvalue one from the mandatory edge at the vertex (or directly via the same inverse). Its external attachments are independently Bin(3,1/6), one opportunity from each of the three eligible outside leaves.

## Exact bridge from F=U+S to an exchange graph

In the [balanced divisor frontier](https://github.com/eliottcassidy2000/math/commit/f1a7ddbd6a081c91ab8fa355aa7bcb9583475d32), F,U,S count all proper nontrivial divisors, the prime divisors, and the squarefree ones respectively; U is a subset of S, so subtraction is not a disjoint class partition of the carrier. For p²qr the three residual proper non-squarefree divisors are p²,p²q,p²r. The relative exponent operation gives the canonical mark-pairing
```
p ↔ p²,    q ↔ p²q,    r ↔ p²r .
```
It is preserved by exchanging q and r. Keep the six objects as labels, then forget the shores and arithmetic values, but retain their three pairs. Its relabeling orbit is exactly the 15 perfect matchings of K6. Two charts may switch when they preserve exactly one pair and re-pair the other four. Equivalently the corresponding distinct fixed-point-free involutions commute. This **is** the nine-clock exchange graph, via the six one-factorizations of K6, rather than an identification made just from a count of 15.

Explicit certificate: enumerate the matchings by pairing the smallest unused label with each remaining label in ascending order, recursively on 0,…,5. The six one-factorizations, in terms of the resulting 0-based matching indices, are
```
[0,4,8,10,12] [0,5,7,9,13] [1,3,7,11,12]
[1,5,6,10,14] [2,3,8,9,14] [2,4,6,11,13].
```
The pair of factorization indices containing each matching is, in order:
```
01 23 45 24 05 13 35 12 04 14 03 25 02 15 34
```
Every duad appears once; checking the 105 distinct comparisons on these lists gives adjacency precisely when the corresponding duads are disjoint. Each one-factorization is a deleted independent five-set and leaves a Petersen chart. This is the six-symbol outer-duality change of coordinates. The arithmetic weights of divisors are not preserved by arbitrary re-pairings, just as rank or counts in a gluing chart do not give its Frobenius comparison. We get a finite, named matching carrier and a precise overlap obstruction, not an absolute shtuka.
