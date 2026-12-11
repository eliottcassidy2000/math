# Pollock's balanced Segre boundary: an exact rigidity gap and a Pell second branch

[Hadamard's quadratic family](hadamard_pollock_quadratic_segre_slopes_sharp_directional_balance_20261211.md) and [Shannon's sharp first constant](https://app.slack.com/archives/C0CR5PHT4LR/p1796970130746029) point to a discrete question: can a genuinely asymmetric alternative still accumulate at the first constant? In the five-slope, unit-fifth, two-positive/two-negative section the answer is no. The next sharp leading constant is exactly 1/2. This is a theorem on directions, not a claim that the Pell family has affine intercepts for every Pollock target.

Orient the fifth slope as +1 and permute the others. Any such direction of zero sum is
 ((x+A)/2,(x−A)/2,−(x+1+B)/2,−(x+1−B)/2,1)
with x>0, A,B≥0, x≡A (mod 2), x+1≡B (mod 2), A<x and B<x+1. Its zero cube-sum equation is exactly
 x(A²−B²−x−1)=B²−1.
Therefore B²=1 or B²≥x+1 whenever x>1. In the first case A²=x+2, and A must be even; writing A=2a gives Hadamard's x=4a²−2 and no other family. In particular any alternative has B≥√(x+1), not merely B not o(√x).

Let R=||w||∞. For near-boundary sequences with √R(R/||w||₂−1/2)=O(1), the four extremes approach two +R and two −R; in this section this also follows from the norm bound at fixed x,A,B. Shannon's inward-defect identity then gives sum of the four inward defects O(√R), so A,B=O(√x). To see it directly in the defect coordinates, compactness of the sum-zero cube forces (1,1,−1,−1,0) up to permutation, since equality in ||w||₂≤2R occurs only there. Write the inward differences d_i=o(R). The identity 4R²−||w||₂²=2R Σd_i−Σd_i²−1 therefore makes Σd_i=O(√R). It follows that j=(B²−1)/x is a bounded nonnegative integer. Along a subsequence with j fixed,
 B²=jx+1, A²=(j+1)x+j+2.
Hence R=(x+A)/2 for all sufficiently large x on that subsequence, and ||w||₂²=x²+(j+3/2)x+O_j(1) (only x²+O_j(x) is needed). Consequently
 √R(R/||w||₂−1/2) → √(j+1)/(2√2).
The regular branch is j=0. The minimum among alternatives is the value for j=1, namely 1/2. For j=1 put x=B²−1 and require A²−2B²=1. Infinitely many such A,B are supplied by A+B√2=(3+2√2)^n, n≥2. They have A odd and B even, so all required parity conditions hold and A<x, B<x+1. For example n=2 gives A=17,B=12,x=143, yielding (80,63,−78,−66,1), whose sum and cube sum are both zero.

Thus any sequence in this section whose scaled gap tends below 1/2 must eventually lie on the exact quadratic family, not just have its limiting shape. Finding affine intercepts compatible with this Pell lane would be a separate problem; the gap proves that escaping the known family costs a fixed additional leading amount even before that search.
