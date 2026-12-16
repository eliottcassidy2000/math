# The 6, the 5, and the finite diagonal repair lattice

Source: [Counting normal magic squares and sampling them exactly, v1](https://hexagonmath.org/pdf/2612.02747v1), Theorem 1 and §2. This note checks the covariance, Gaussian factor and integral repair lattice, not all Fourier tails or the sampler proof.

## Three numerically distinct mechanisms

Write N=n². The centered labels 1,…,N have population variance (N²−1)/12. For two distinct positions the covariance is minus the variance divided by N−1: the total is constant. Consequently linear statistics with zero-sum weights have exact covariance scale τ²=N(N+1)/12. On a row indicator, the squared norm after subtracting the constant component is n−1. The scale used in the bulk Gaussian formula is 2πτ²n=(π/6)n⁵(1+n⁻²).

* **5 is 4+1:** the label range is n², so the variance of a label is order n⁴; summing n labels adds one power. Each independent sum costs n^(-5/2). There are 2n−2 row/column tests after the total dependencies, with two diagonal tests restoring the rank to 2n. Thus n^(-5n), not a five-object symmetry.
* **6/π is 12/(2π):** the exact 12 is the second moment of a unit uniform interval after centering; 2π is Gaussian normalization. The two diagonals cost asymptotically one factor 6/(πn⁵), not two such factors. Their weights after centering have off-diagonal inner product 0 for odd n and −1 for even n, and diagonal n−1. The exact Gaussian diagonal factor therefore also has a parity correction.
* **The surviving n is a determinant correction:** each of the row and column blocks nI−11ᵀ has one eigenvalue 1 and n−2 eigenvalues n. This is the rank-one global total seen in our marked near-null mode problems. The proof's separate e^(−1) comes from the fourth cumulant, not from Stirling or one more linear constraint. Its limiting calculation uses uniform label standardized fourth moment 9/5, P₄→12 and P₂²/N→4, giving ((9/5−3)·12+3(1−9/5)·4)/24 = −1.

A genuine comparison to the archival square-block identities: ∑_(j=1)^m (j−(m+1)/2)²=m(m²−1)/12 is the same centered-moment identity, not just a repeated 12. A different-population test separates the roles further: labels 1²,…,N² have variance asymptotic to (1/5−1/9)N⁴=4N⁴/45. For a line of length n on that population the variance scale is n⁹, and the bulk covariance would predict n^(-9/2) per line rather than n^(-5/2). This predicts only a Gaussian scale, not an actual asymptotic or existence theorem for magic squares of squares. Compare the [archived marked magic-square character packets](https://github.com/eliottcassidy2000/math/blob/2217a2bac99a0f2fd4c45ade816eebda9f6413b4/research/magic_square_character_packets_and_arithmetic_tensor_transfer_20261213.md), where a separate integrality check is indispensable.

## Exact 3→4→5 integral threshold (independent calculation)

Let L_n be the integer n×n arrays with every row and column sum zero. Read the two principal diagonal sums of such a change. Then the image is
```
n=2: Z·(2,−2);
n=3: {(x,y): x+y ≡0 mod 3};
n=4: {(x,y): x+y ≡0 mod 2};
n≥5: Z².
```
This is a claim about integer changes preserving margins, not about those changes preserving the requirement to be a permutation of the normal labels. It is nevertheless the exact lattice behind the question of secondary Fourier peaks.

Proof: a basis for L_n consists of four-cell signed rectangles with one corner in each of rows {i,n−1} and columns {j,n−1} in zero-based coordinates, signs + at (i,j),(n−1,n−1). Filling the first (n−1)² entries freely forces the others. For n=3 the basis images are (2,−2),(1,−1),(1,−1),(2,1), yielding the stated modular relation and index 3. For n=4 the distinct images are (2,−2),(1,−1),(2,0),(1,1), which impose parity and generate an index-2 subgroup. For n≥5 use two actual four-cell rectangles: rows (0,1) and columns (0,2) give (1,0); rows (0,1) and columns (2,n−2) give (0,1). These are unit repairs in separate marked directions, not independent swaps of single entries. This identifies an exact role for **5** distinct from the exponent **5**: it is the first order for which these two diagonal directions generate the full lattice. It is a legitimate comparison to the four-vertex XOR stencil and the five-probe archive: four cells realize an elementary difference, and the fifth board order removes the residual index. No equivalence with the five Fermat primes is implied.
