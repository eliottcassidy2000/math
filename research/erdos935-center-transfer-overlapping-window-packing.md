# Overlapping center inequalities strengthen the block discard bound

Take the center inequality derived in the [threshold-12 spectral transfer](https://github.com/eliottcassidy2000/math/blob/0b7e0a89c67024612f267f847900d72050e36b20/research/gauss-erdos935-threshold12-spectral-discard-transfer.md) from the announced [powerful-progressions preprint](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/paper.pdf) as a premise. This note is a deduction from that premise, not independent verification of the preprint.

For fixed r≥3 let c=(12√3−19)/21, γ=1.801−2.313/r, λ=1+cγ, β=c(1+γ). On a fixed block n,…,n+k−1 write a_i=(n+i)/B_r(n+i), where B_r is the entire r-full part. If the center of a triple is i, the product of simple-prime factors of the triple is at most a_(i−1)a_i a_(i+1). The cited transfer gives it a lower bound of order n^c B_r(n+i)^(cγ). Substitute B_r(n+i)=(n+i)/a_i to obtain
```
log a_(i−1) + λ log a_i + log a_(i+1) ≥ β log n − O_(r,k)(1).
```
The whole-product discard differs from the product of the a_i only by a bounded factor through the repeated-prime seam.

## Sharp four- and five-site deductions within these constraints

On four sites sum the two centered inequalities. The two interior variables are charged at rate λ+1 and the endpoints at rate 1. Hence whole-product discard is ≫ n^[2β/(λ+1)]. The exponent is best possible in these inequalities alone: zero endpoint loads and equal interior loads β/(λ+1) satisfy both at equality.

On five sites average the inequalities centered at sites 2 and 4 (one-based labels). Each variable then has coefficient at most 1 because λ<2. Hence the discard is ≫ n^β. This is also the optimum of the three linear inequalities alone: put all normalized log mass β at site 3 and zero at the others. The ignored middle-centered inequality already holds with slack since λ>1. It is a statement about the formal constraints, not an integer construction.

For r=12, the four-site exponent is about 0.207 and the five-site exponent about 0.307. These beat the one-triple exponent of about 0.195 on each of those widths, because the allowed log-discard coordinates must pay for more than one named center. For longer blocks, any nonnegative weighting of the center inequalities whose resulting load at every site is at most 1 gives exponent β times the total center weight. In particular tile the block by consecutive panels of widths 3,4,5, with respective exponents β/λ, 2β/(λ+1), β, and add their bounds (or keep the entire weighted interval LP). This is conditional on the announced center inequality and does not reach the exponent 2 in #935.
