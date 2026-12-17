# The high-defect end of the alternating-wheel frontier is quadratic

The [low-defect first edge](https://github.com/eliottcassidy2000/math/blob/5738bdcd804371be4abc50d027cf5b540a5ba272/research/littlewood-gilbreath-alternating-wheel-first-defect-edge-marked-limit.md) has retained density 1/2+2δ through δ=1/12. At the other end the law is different: **at defect budget 1/2−ε, the optimal omission density is Θ(ε²)**. Densities are per eligible site. This holds for iid fair mod-4 colors and, in the long-run-first order of limits, for the growing primorial wheel. The constants are absolute; the claim near saturation is order-sharp, not an exact frontier.

## Lower bound on omissions: a stopped walk pays for phase flips

For a block of N consecutive eligible vertices write Z_i=+1 if the original i-th half-gap matches a fixed indexing of the alternating target, and −1 otherwise. In a fair independent residue-color word these signs are iid fair: the first color and the consecutive XORs give a bijection from color words to one initial color and independent XORs.

A subsequence omitting d vertices changes the target sign on original gaps by a piecewise constant sign sigma, with at most d flips (parity of the number omitted so far). There are at most 2d original gaps incident to omissions and at most d new non-adjacent gaps. Thus the match-minus-defect score on retained gaps within this block is at most

    3d + Σ sigma_i Z_i.

The entering sign may be either one. To bound the maximum over all adaptive deletions, approximate the partial-sum walk S by a staircase reset to S whenever it first moves h units from the last reset, with h a positive integer. If C_h is the number of resets, the staircase has total variation h C_h and the residual lies in (−h,h). Summation by parts charges at most 2h(d+1) for the signed residual. The same bound therefore holds for every subsequence, with no independence assumption about its choices:

    score ≤ (2h+3)d + h C_h + 2h.

For iid signs E C_h≤(N−1)/h². Indeed the residual squared increases by one in conditional expectation each step before reset, and a reset subtracts exactly h². At positive integer h the result also holds conditional on N when N comes from the marked Poisson law.

For a long iid word or for each long wheel scan, apply this inequality on blocks. At most one retained gap per block boundary was not counted, so add one per boundary. For wheels of eligible density ρ_y, take blocks of integer length H=floor(λ/ρ_y). Average the deterministic inequality over all shifts of the block grid modulo H: the local reset term becomes its uniform-translation mean per block, and the total omissions stay fixed. The [marked local Poisson law](https://github.com/eliottcassidy2000/math/blob/d686a99094669466eafe37b95a6c6fb37913b52a/research/littlewood-gilbreath-growing-wheel-marked-poisson-clock.md) transfers the expected reset count by bounded second moments, since C_h is no larger than the candidate count. First take the long-run average on each wheel; let y grow at fixed λ, then send λ to infinity. The boundary terms are O(h/λ). This gives the normalized inequality

    R − 2δ ≤ (2h+3)(1−R) + 1/h,

where R is retained density and δ is defect-budget density, with vanishing errors along the limiting wheels. The iid long-run version follows by the same fixed-block averaging and the law of large numbers. At δ=1/2−ε choose h=ceil(1/ε); then 1−R≥ε²/(2+6ε).

## Upper bound on omissions: two marked deletions can reverse a favorable interval

Divide candidates into even-size blocks of L vertices. In each block either keep every vertex or delete the second and penultimate vertices, whichever improves match-minus-defect score. Both options preserve the two ends and the phase supplied to the next block because they differ by an even deletion count. The L−5 original untouched gaps between the two deleted vertices reverse sign; at most four original boundary gaps disappear and two new gaps appear. If S_mid is the sum of the middle L−5 unaltered signs in the unmodified phase, the score gain from choosing the better option is at least

    2 max(−S_mid,0) − 6.

In a fair word this has mean at least E|S_mid|−6 ≥ sqrt((L−5)/3)−6. The last inequality follows from E S_mid²=L−5, E S_mid⁴≤3(L−5)² and Hölder interpolation. The base score has mean zero. There are at most two omissions per L candidates; for large L the gain in score density is at least c/sqrt(L), for an absolute c>0. Since defects equal half the number of selected gaps minus half the score, choosing L a sufficiently small fixed multiple of ε^(−2) attains budget 1/2−ε with O(ε²) omissions.

To make the same construction for real wheel integers, group complete L-candidate chunks inside H-blocks of integer length, leave leftover candidates unchanged, and charge at most one inter-block score per boundary. Take the minimum total score of the construction over the two entering phases. In the marked Poisson limit, for fixed L and large λ, the normalized minimum has liminf at least (sqrt((L−5)/3)−6)/L: both phase scores converge to their mean rate by the law of large numbers, and the candidate counts give uniform integrability. The selected phase may depend on all previous blocks; the minimum handles it. Average over grid offsets and choose one with at least the mean minimum score. The omission bound holds for every offset. This produces the asserted wheel witness in the same order of limits.

This is a finite-wheel / marked-Poisson optimization result. It does not say that consecutive primes behave like the limiting colored wheel or that their iterated absolute differences satisfy Gilbreath.