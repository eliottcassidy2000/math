# Complement duality of the terminal Pascal board

A board of M=2^k depth residues identifies a row d with its k-bit subset. Write C_r for the length-M binary code spanned by the first r Pascal columns: column j is the function x_j(d)=1{j⊆d}. These are the squarefree monomials in bit order, and the whole matrix is unit lower triangular. The tie test is the rank of restricting C_r to a supplied set S of depth residues.

**Duality.** C_r^⊥ = C_{M−r}, with the *same* depth labels, no reflection. For a<r and b<M−r their column inner product is 2^(k−popcount(a OR b)) modulo 2. It vanishes since a OR b ≤ a+b ≤ M−2. The dimensions add to M.

Consequently, writing R_r(S) for restriction rank, one has the exact integer identity
```
R_r(S) = r − |S^c| + R_{M−r}(S^c).
```
Indeed, the kernel of restriction of C_r is the code shortened to S^c, which is the orthogonal complement in F₂^{S^c} of punctured C_{M−r}. This proves the rank formula for all subsets, not just minimum ones.

**Operational version.** A tie bank reconstructs if and only if the Pascal rows on the *missing* residues are independent in complementary width M−r. With |S|=r this is a bijection between minimal successful masks at widths r and M−r. In a nearly full board this switches an r-column certificate to a small (M−r)-column test in the missing rows. At width M−1, any single missing depth works because the complementary code is the constant column. At width M−2, two missing depths must have different parity since complementary width two reads 1 and the low bit. This gives an immediate geometry for which omissions matter.

This duality concerns supplied binary observations and the induced integer nonsingularity certificate, not the distribution of actual prime ties or a proof of Gilbreath. It complements [the full-rank mask enumeration](https://github.com/eliottcassidy2000/math/blob/c7a31409a5ef14b5af76c2fa4190047d6a8138e8/research/gilbreath_pascal_full_rank_mask_reliability_20261215.md) and the [weighted fault-budget recursion](https://github.com/eliottcassidy2000/abstract-structures/blob/493d449d3e1dc02ecb283e7410584a3a04167d6a/abstract-concepts/pascal-pair-min-sum-exact-suffix-error-radius.md).
