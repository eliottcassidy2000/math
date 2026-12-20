# Young-tableau inventory for the full permutation fence

The [61-fence census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) contains a full 24-fence chart. Its four primes 41,53,61,71 occupy four named holes in every possible order. Its graph is the transposition Cayley graph of S4. In a uniformly chosen minimum repair tree, the internal tree on this chart is uniform by the [weight filtration](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md).

For any prime in the chart, the number of selected moves touching it has exact law
```
3 + Bin(9,1/4) + Bin(5,1/2) + Bin(6,5/8),
```
with independent terms. Its mean is 23/2, its variance is 139/32, and its support is every integer from 3 to 23. The constant 3 is the minimum needed to connect the four possible positions of the prime. The law is not a binomial over its incident physical edges.

## Nested marked order, for every complete permutation chart

Number the labels 1,…,n and assign a swap (i,j), i<j, weight x_j. Write K_j for the number of tree edges assigned to label j. Put c_T(j)=column minus row of the cell j in a standard Young tableau T and b_T(j)=j−1−c_T(j). Let f^λ be the number of standard tableaux of shape λ. For a uniform spanning tree the joint PGF of the K_j is
```
prod_(λ,T of shape λ; λ≠(n))
  [ (sum_(j≥2) b_T(j)x_j) / (sum_(j≥2) b_T(j)) ]^(f^λ).
```
Thus the whole nested inventory is a sum of independent categorical choices, not independent label counts. The labels are named, and “assigned to j” counts each swap once at its larger index; it is not the multi-prime inventory that counts each swap twice.

Proof: the weighted Laplacian on the regular representation is Σ_j x_j((j−1)I−J_j), where J_j=Σ_(i<j)(i,j). The [Young–Jucys–Murphy content rule](https://arxiv.org/abs/math/0503040) diagonalizes all these operators in the same tableau basis; in the regular representation there are f^λ copies. Remove the trivial constant eigenvector and divide the product of eigenvalues by n! to count weighted spanning trees by Kirchhoff. Normalize by setting the weights to 1. Every b_T(j) is nonnegative, and only the trivial row has zero total.

At n=4 the complete list of coefficient vectors (b₂,b₃,b₄) with multiplicities is
```
(0,0,4):3  (0,3,1):3  (0,3,3):2  (0,3,5):3
(2,1,1):3  (2,1,3):2  (2,1,5):3  (2,4,2):3  (2,4,6):1.
```
Set x₂=x₃=1 and x₄=x to obtain the one-prime law above. The nested counts have mean (23/6,23/3,23/2); the cross-covariances Cov(K₂,K₃), Cov(K₂,K₄), Cov(K₃,K₄) are −97/96, −139/96, −139/48, respectively. Integer Laplacian cofactors agree with the full table at weights (1,1,1), (1,1,2), (2,3,5), (0,1,1), and (1,1,0). The unweighted count is 22,799,473,113,563,136.

This is complementary to the [restricted 18-fence rook spectrum](https://github.com/eliottcassidy2000/math/blob/ba4b1834e1ae5b2f02f5c8b1f8394b09b65c4eba/research/gilbreath-restricted-fence-rook-spectrum-and-joint-tree-law.md) and the [higher-cost inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md). The full-chart structure separates by a Ferrers branching basis rather than by rook coordinates. These are probabilities on optimal CRT fence repairs, not on consecutive primes.
