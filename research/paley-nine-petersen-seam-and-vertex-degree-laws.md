# Two exact switch-count laws in the nine-clock

The [nine-clock duad graph](https://github.com/eliottcassidy2000/math/blob/0d8544b5afd1590091fe17849e9db764a984969a/research/paley-nine-duad-exchange-six-petersens-and-final-spheres.md) identifies uniform minimal marked repairs with uniform spanning trees of KG(6,2). Extend the [named pair correlation](https://github.com/eliottcassidy2000/math/blob/10bc8789edcc811bbfc51d7c1ba4e8db58fb7ac8/research/paley-nine-random-minimal-repair-switch-correlations.md) to two complete one-variable laws, without enumerating final gluings.

1. The degree of one marked tetrahedral piece has law
```
1 + Bin(2,1/5) + Bin(3,7/45).
```
2. At any intrinsic Petersen deletion, the number X of switches between the five removed pieces and the ten-piece Petersen subgraph has law
```
5 + Bin(4,1/3) + Bin(5,3/5).
```
The binomial terms in each formula are independent. In particular the Petersen-induced forest has X−4 connected components (mean 16/3). It stays connected with probability (2/3)^4(2/5)^5. Conditional on that event it is a uniform Petersen spanning tree, since each outside piece then has exactly one of its six outgoing choices, independently.

## One marked piece

Weight every edge incident to the marked vertex by x rather than 1. If A denotes the exchange adjacency, its Laplacian inverse on constant-orthogonal vectors is (8I+A)/45 there, from the adjacency spectrum −3 and 1. Let E contain the six incidence columns directed away from the marked vertex. By the determinant lemma on that constant-orthogonal subspace, the normalized tree generating function is det(I+(x−1) K), K=E^T L^+ E. Its diagonal entries are 14/45 and its off-diagonal entries (6+A_ij)/45 for distinct neighbors. Those six neighbors induce exactly three disjoint edges. Thus K=(8I+6J+A_(3K₂))/45 has eigenvalues 1 once, 1/5 twice on the differences between the three pair constants, and 7/45 three times on antisymmetric pair directions. Multiplying the normalized Bernoulli factors gives the law.

## The Petersen seam

Take the five independent pieces through one fixed symbol and the ten pieces avoiding it. Weight only their crossing edges by x. The block of the weighted Laplacian on the independent five is 6xI. Cross incidence is C=J−H, where H is the five-symbol versus ten-pair incidence. The inside block is (3+3x)I−A_P, with A_P the Petersen adjacency. Delete one row and column inside, and eliminate the five outside rows by a Schur complement. The tree count is (6x)^5 times that inside cofactor of
```
S=(3+3x)I−A_P−(x/6)C^TC.
```
On the ten-pair constant direction the eigenvalue is zero. On the four-dimensional zero-sum symbol range of H^T it is 5+(5/2)x: there A_P=-2 and C^TC=3. On the five-dimensional perpendicular remainder it is 2+3x: there A_P=1 and C^TC=0. These follow directly from HH^T=3I+J and A_P=J−H^TH+I. The cofactor is (5+(5/2)x)^4(2+3x)^5/10. Normalizing the resulting tree count at x=1 gives the asserted law. The argument for positive real x identifies the polynomial, so it also covers zero edge weights by continuation. These are counts of local switches in the marked finite model, not statements about unmarked sphere types.
