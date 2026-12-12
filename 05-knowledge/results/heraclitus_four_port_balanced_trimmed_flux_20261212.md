# The four-port defect reduces to one trimmed flux, up to O(n)

Let S be the skew sign matrix of a doubly regular tournament of order n and E_min the least full squared directed-triangle pair defect over regular four-vertex extensions. Starting with the [uniform negative n^(3/2) result and flux formula](https://github.com/eliottcassidy2000/math/commit/10683bac0d444bc1b0a7c55f5d0995b6daac35d2), there are two refinements:

1. Every exact minimizer has its three contact populations within O(sqrt(n)) of n/3, not just O(n^(3/4)).
2. Up to a uniform O(n) error the exact coefficient of the negative term is the maximum of a **single-fan trimmed linear read**. It suffices to examine one new-vertex board type and use populations within O(1) of n/3.

For the explicit read, choose fixed k₁,k₂ even and k₃ odd, each within O(1) of n/3 and totaling n. Pick a signed vector u supported on k₁ sites, with as many plus as minus. Sort the values (Su)_j on its complement into nondecreasing order y₁,…,y_(n−k₁). Pair them in order with the weight list W consisting of
```
k₂/2 copies of −2, (k₃−1)/2 copies of −1,
(k₃+1)/2 copies of +1, k₂/2 copies of +2.
```
Write M(S)=max_u Σ_j y_j W_j. Then, uniformly in the core,
```
E_min(n,S) = 11 n²/24 − M(S) + O(n),
c n^(3/2) ≤ M(S) ≤ (sqrt(5)/3) n^(3/2) + O(sqrt(n)),
```
with some absolute c>0 for sufficiently large n. The explicit trimmed functional retains the actual skew matrix; it is not asserted to have the same normalized limit for different cores.

## 1. Random pair exchanges sharpen regularity of the optimum

Use the prior notation X=(x₁,x₂,x₃), where columns are signed, disjoint fans, k_i=||x_i||², and write h=Xᵀ1 for their small signed totals. Full regularity fixes D1=Vh for the four new ports. With D fixed put d_ij=(VᵀDV/4)_ij, F=Σ_(i<j)d_ij x_iᵀSx_j. The inherited uniform expansion is
```
E = 11n²/24 + Σ_i (k_i−n/3)² + F + O(n).
```
Its spectral bound F=O(n^(3/2)), and comparison with any legal near-balanced board, first give k_i=n/3+O(n^(3/4)) for every minimizer. Thus during balancing all positive and negative populations in each type are ≫n, since h is bounded.

To transfer two sites from a surplus type i to a deficit type j while retaining h, choose one + and one − site uniformly inside i. With z their signed difference, update x_i→x_i−z, x_j→x_j+z. The change in F is linear in z: the only potentially quadratic term is zᵀSz=0 by skew symmetry. Its expectation is obtained by substituting E z, whose Euclidean norm is O(n^(−1/2)) because each sign population is ≫n. The coefficient vector multiplying z is a fixed bounded linear combination of Sx_l, so its norm is O(n), since ||S||=sqrt(n) and ||x_l||≤sqrt(n). There is therefore a legal transfer increasing F by at most O(sqrt(n)).

Fix target populations within O(1) of n/3 with the same parities as h. Balancing requires O(R+1) pair transfers, where R²=Σ_i(k_i−n/3)². Comparing the resulting E with the optimum gives R²≤O(sqrt(n)(R+1)+n). Thus R=O(sqrt(n)). The whole transfer then incurs O(n) flux, so restricting to balanced populations makes at most O(n) difference in E_min. No distribution assumption on S beyond its skew norm is used in the pair-transfer argument.

## 2. One board type suffices

The entries h and d are integers: the change-of-basis formula for each is a sum of four values ±2 divided by four. Indeed the two columns used in each product split the labels into two pairs by the ratio of their signs (for h the other column is all ones). The new-port skew matrix D has squared Frobenius norm 12. In the orthonormal basis (1/2,V/2) its first column off the diagonal is h, so
```
sum_(i<j) d_ij² = 6−||h||².
```
Since h_i≡k_i mod 2 and n is odd, the parity of ||h||² is odd. Thus the absolute d patterns are (1,0,0), (1,1,1), and (2,1,0) up to permutation. The first two are in the convex hull of the signed permutations of (2,1,0): equivalently on a given triple T, their dot products in absolute value cannot exceed twice the largest |T| plus the second-largest |T|.

For any fixed fan triple T_ij=x_iᵀSx_j, place its two largest-magnitude entries on the nonzero pairs of the board with (d₁₂,d₁₃,d₂₃)=(2,1,0); they have a common fan and their signs can be set independently by flipping the other two fans. This board is obtained from the explicit board in the linked proof by interchanging the assigned coefficient labels and, if necessary, flipping signs. Equivalently one may keep that explicit board with d=(1,2,0) and swap the names of the two other fans, carrying the odd count with its label. The target signed totals are the ones belonging to that fixed board. Relabeling and changing O(1) sites returns any balanced fan triple to its required count parities and small signed totals. This costs O(n) in F: each site alteration sums against at most n signed entries. Hence minimizing over that board type already achieves the unrestricted optimum to within O(n).

With the original fixed board d=(1,2,0), h=(0,0,1), its minimizing flux for fixed x₁=u is −max Σ_j (Su)_j (x₂+2x₃)_j. For a weight-2 fan the negative and positive counts are then (k₃−1)/2 and (k₃+1)/2, and for the weight-1 fan they are k₂/2 each. This differs from the weight convention stated above by a swap of the two populations and the placement of the one odd sign. As every count is n/3+O(1), changing between these two prescribed lists touches O(1) rows and costs O(n) (in fact the sorted scalar lists differ at only O(1) places, each bounded by n). Thus the balanced trimmed formula with either convention holds with the same error. The optimization over the complementary fan assignments is now exact by the rearrangement inequality, since a swap eliminating an inversion never lowers the dot product.

## 3. A simultaneous spectral ceiling

At balanced populations let W₀=X diag(k_i^(−1/2)), with orthonormal columns. The 3×3 skew compression W₀ᵀ S W₀ has norm at most sqrt(n), and for a real skew 3×3 matrix the squared norm equals the sum of squares of its three upper entries. Consequently
```
sum_(i<j) T_ij²/(k_i k_j) ≤ n.
```
Apply Cauchy–Schwarz in the three coordinates, rather than bounding the cross terms individually. The (2,1,0) board has sum of squared coefficients five, giving M(S)≤sqrt(5)n^(3/2)/3+O(sqrt(n)) in the stated weight convention as well: the fan vectors there have the same balanced support sizes. The lower bound follows from the earlier witness and the O(n) balanced reduction. This is a simultaneous ceiling, not a proof of attainment across cores.
