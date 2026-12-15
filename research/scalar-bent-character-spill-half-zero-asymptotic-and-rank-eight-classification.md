# Bent character digits force asymptotically half their zeros to spill

Continue the [rank-eight exact witness and middle-degree moment bound](https://github.com/eliottcassidy2000/math/blob/33725e13dfdb45de81d0d03876c538d4f1f01710/research/scalar-character-bent-second-digit-spill-moment-rank.md). Let (q=\sum_{i=1}^m x_{2i-1}x_{2i}\bmod2) and let f be an integral virtual sign character, f(0)=0, divisible by 4 with f/4≡q mod 2. Call a zero of q a next-digit spill if f/4≡2 mod 4 there. For every m≥4 their number is at least
$$
[z^{m-3}]\frac{(1+z)^{2m+2}}{1-z^8}.
$$
The first values for ranks 8,10,12,14,16,18 are **10,66,364,1820,8568,38760**. The lower bound is (4^m/4+o(4^m)), so at least asymptotically half of the zeros spill. For the next digit alone this is asymptotically sharp. Total integral support beyond the next digit may cost more.

## Use lower moments as well as the middle Gram

Let g be the indicator of next-digit spills, S its support, and d=m−3. As in the previous proof, g has degree at most six with fixed top form
`w=Σ_(i<j<k) y_i y_j y_k`, (y_i=x_{2i-1}x_{2i}).
View top forms in the squarefree associated graded ring (a repeated coordinate in a product vanishes in the top degree). Let R_ℓ be the rank of multiplication by w from degree ℓ to degree ℓ+6. For ℓ≤d its exact block rank is
$$
R_\ell=\sum_{s+2k=\ell}\binom m s 2^s
  \sum_{i\equiv k\bmod4,\ 0\le i\le k}
   \left(\binom{m-s}{i}-\binom{m-s}{i-1}\right).
$$
Indeed fix the s split pairs and their chosen coordinates in a source monomial. The k full pairs acquire three additional full pairs by multiplication, disjoint from the first k. The result is the subset-inclusion block from k to k+3 on m−s pairs. The parameter condition for [Wilson's diagonal form](https://www.sciencedirect.com/science/article/pii/S0195669813800467) holds because ℓ≤m−3; its diagonal terms are odd exactly for i≡k mod4.

Write t for the dimension of evaluations on S of polynomials of degree ≤d−1. If a polynomial F vanishes on S, then gF=0; hence its top form of degree ℓ is in the kernel of multiplication by w. On each filtered level this forces the dimension of evaluations to rise by at least R_ℓ. Thus (t\ge\sum_{\ell<d}R_\ell). The middle Gram from the earlier note has rank exactly R_d (multiplication by w followed by complementary-coordinate indexing). In the even-weight space modulo its all-ones radical, choose an R_d-dimensional nondegenerate subspace of the middle evaluation span. All low-degree evaluations are orthogonal to it and to each other, since their products with g have degree strictly less than 2m. Their image has dimension t−1, because they include the all-ones vector. A totally isotropic subspace in a nondegenerate alternating space of dimension D has dimension at most D/2. It follows that
$$
|S|\ge R_d +2t\ge R_d+2\sum_{\ell<d}R_\ell .
$$
This is the gain over using only the middle Gram rank.

Up to degree d, the rank generating function is
$$
\sum_\ell R_\ell z^\ell=\frac{1-z^2}{1-z^8}\sum_{s=0}^m\binom m s(2z)^s(1+z^2)^{m-s}
=\frac{1-z^2}{1-z^8}(1+z)^{2m}.
$$
Here k−i ranges over nonnegative multiples of four in the inner diagonal count. Multiplying by (1+2z/(1-z)) gives the claimed coefficient. The coefficient is exactly half the sum of degree-(2m+2) binomial coefficients in residue (m-3\bmod8): reflection about m+1 swaps the two halves and there is no central term in this residue. The eighth-root filter bounds that residue sum by its uniform main term plus (O((2\cos(\pi/8))^{2m+2})). Since q has (2^{2m-1}+2^{m-1}) zeros, this forces half their mass asymptotically. The simple legitimate lift (f=4\sum_i y_i) is a virtual character and has next-digit spill exactly when the number of active pairs is 2 mod 4. The binomial law with parameter 1/4 is asymptotically uniform mod 4, so this lift matches the leading lower bound for the next digit, without claiming to minimize later support.

## All minimizing supports in rank eight

The previous explicit witness proves the minimum ten. In dimension eight, let V be the 8×10 matrix with the ten next-digit spills as columns. The fixed moment is (VV^T=J), with J the matrix of the split symplectic pairing. Thus the kernel has dimension two and is nondegenerate for the ambient binary dot product. Its two generators can be taken as the all-ones vector and an odd-weight vector r. The projection onto the row space of V is (V^TJ^{-1}V). At two different column indices x,y its entry is (1+r_x+r_y), as follows by subtracting the projection onto span(1,r). Therefore the two groups of columns indexed by r=0 and r=1 are mutually orthogonal, with pairwise pairing one inside each group. Each group sums to zero.

Each group has odd size w. Because every column lies in q=0, polarizing the zero sum gives (inom w2=0\pmod2), so w≡1 mod 4. Neither group has size one, since its sole column would be the identity, which is fixed. Their sizes are therefore 5 and 5. The two internal sums are the only linear relations, so each group spans an elliptic four-space: its five displayed nonzero isotropic vectors are all its nonzero zeros (the other ten nonzero vectors are pairwise sums with q=1). The two spaces form an orthogonal decomposition. Conversely every such decomposition is isometric to the two elliptic charts of the previous witness, so all these supports occur. This is an exact support classification for a scalar character digit, not a claim of an arithmetic projective lift.
