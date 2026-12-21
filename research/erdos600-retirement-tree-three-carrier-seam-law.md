# A three-carrier random-tree law at the retirement seam

**PROVED in the sparse ternary host.** Refine the [seam-and-origin count](https://github.com/eliottcassidy2000/math/blob/b2b8a0e5aab725bea320aa8b84c70e85a89634c9/research/nemenyi-retirement-random-tree-seam-and-origin-law.md) by keeping the two shores separate. Compare the unpadded union core at active dimension a≥2. It is two copies of the punctured a-cube joined at their singleton ports by a matching, with one restored common origin joined to all 2a ports. Let D+ and D− count tree edges from the origin into the respective shores; let S count matching edges. Put κ=(a−1)/(1−2^(1−a))−1.

The exact joint generating function is

    E[x^D+ y^D− z^S]
      = (xy+xz+yz)/3
        · [((κ+x)(κ+y)+z(2κ+x+y)) / ((κ+1)(κ+3))]^(a−1).

Thus the forced part omits exactly one of the three carriers, uniformly. As a→∞, the rest converges jointly to three independent Poisson variables of means 1,1,2, independent of that forced choice. The three individual pairwise covariances all tend to −1/9, whereas combining the two origin shores gives the previously found −2/9. This is a three-way exclusion, not simply negative association between the aggregate degrees.

## Two by two response, without aligning the shores

For one punctured cube the singleton-port Schur response from the [exact tree-count law](https://github.com/eliottcassidy2000/math/blob/088947f0bf248b73ca4586b75e17868ad1d5b4eac/research/euler-erdos600-retirement-exact-spanning-tree-seam.md) is κ(I−J/a), where J is the all-ones a×a matrix. Delete the row and column of the restored origin in the weighted matrix-tree formula. Giving weights x,y to the two origin stars and z to the matching gives a boundary operator with diagonal blocks κ(I−J/a)+(x+z)I and κ(I−J/a)+(y+z)I, and off-diagonal blocks −zI. The internal determinants are independent of x,y,z. The constant port mode gives the determinant xy+xz+yz. Each of the a−1 orthogonal modes contributes the determinant ((κ+x)(κ+y)+z(2κ+x+y)). Divide by the value at 1,1,1.

The nonconstant-mode factor has constant coefficient κ², linear coefficients κ,κ,2κ, and quadratic coefficients 1 on xy,xz,yz. After substituting x,y,z in [0,1] and raising to the (a−1)-th power, the quadratic terms are O(a^−1) in the logarithmic expansion of the normalized factor, and the linear terms give the three independent Poisson means. Alternatively each factor is a probability experiment with possible outputs none, one carrier, or a pair of carriers, and the expected number of quadratic outcomes tends to zero.

## Exact no-seam conditioning

Putting z=0 shows
    P(S=0) = (1/3)·[(κ+1)/(κ+3)]^(a−1) → exp(−2)/3.
Given no seam, D+ and D− are **independent** and each has law 1+Bin(a−1,1/(κ+1)). This is exact at every a, not just asymptotic: both origin shores are forced and the remaining factors separate. Equivalently the two trees in the ordinary cubes sharing the restored origin are independently uniform on that event.

For completeness write Z=(κ+1)(κ+3). The finite covariances are
    Cov(D+,D−) = −1/9 − (a−1)/Z²,
    Cov(D+,S) = Cov(D−,S) = −1/9 − (a−1)/(κ+3)².
They follow by reading the pair monomials in one mode and adding the covariance from the forced part. At a=2 each original square has four trees, so there are 16 seam-free trees out of 96. The formula agrees: κ=1 gives (1/3)·(2/4)=1/6; the two shore degrees on that event are independent and each is 1 or 2 with equal probabilities.

This describes a statistic in the retirement witness for [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean), not a new bound in arbitrary graphs.
