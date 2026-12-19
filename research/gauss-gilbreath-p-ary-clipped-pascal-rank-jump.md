# Clipped Pascal rank at any prime, by residue split and one rank-jump bit

[Hardy's binary seam recursion](./hardy-gilbreath-seam-rank-binary-decimation.md) has a p-ary formulation without carrying a p-dimensional image table. Work over F_p with adjacent difference D, a length-N row and independent free sites A⊆{0,…,N−1}. Put B=A^c and let R(B,s) be the rank of the columns (binom(i,j))_(0≤j<s), i∈B. Then
```
rank D^s restricted to A = |A|−s+R(B,s),  0≤s≤N.
```
Indeed the first s binomial sequences form a basis for the kernel of D^s: their discrete derivatives lower the binomial index, and their first s rows form an invertible triangle. Requiring zero on B reduces the kernel to dimension s−R(B,s).

For s=pq+t, 0≤t<p, let B_r={floor(i/p): i∈B, i≡r mod p}. Each child returns the **pair** (R(B_r,q),R(B_r,q+1)). Let U be the sum of their first entries and J the number of children whose second entry is larger. Then the parent returns
```
(R(B,s),R(B,s+1)) = (U+min(t,J), U+min(t+1,J)).
```
This includes t=p−1, when the second rank is the sum of all the children's second entries. At s=0 the pair is (0,1[B nonempty]); empty B gives (0,0) at every depth.

Proof: interpret each column as (1+y)^i mod y^s. For i=pj+r this is (1+y)^r(1+y^p)^j. In each of the q complete residue layers, the p vectors of local coefficients of (1+y)^r form a basis. The low layers thus have rank U and their null relations split by residue child. From a child r a low-null relation supplies a one-dimensional top contribution exactly when its rank jumps from q to q+1; if it does, that contribution is a multiple of (binom(r,0),…,binom(r,t−1)). Any t such vectors are independent by the ordinary Vandermonde determinant on distinct r in F_p, since all binomial denominators below p are invertible. Hence the truncated top rank is min(t,J). The same proof handles the parent second rank, so only rank plus a jump bit is retained during decimation. For fixed p, the work with support lists is O(N(1+log(s+1))). No full matrix is required. The old binary constant-present bit is rank(D^s|A)−rank(D^(s+1)|A), since applying one more clipped difference kills exactly the constant line when it was present.

Exact replay: for p=2,3,5, all N≤8, all supports A and 0≤s≤N, explicitly differentiate each coordinate vector and compare its modular Gaussian-elimination rank. All 12,288 cases agree. The extension outside p=2 concerns the linear modular difference model, not absolute differences of general integer heights. Three archive moves: Rule 90 address decimation, the Newton binomial basis (no factorial division in the long grid), and the determinant-ranked marked overlap that pays only for independent child jumps.