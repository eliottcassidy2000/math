# Where the carry transition sits inside a marked row

Euler's [whole-triangle carry theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/74448db26074df4722c5b83adbfa7464c64f0a9e) has variance 3m/4 at dyadic depth 2^m. Here is its finer disintegration: m/4 comes from the positions of the rows' transition centers, and m/2 from the spread within a typical row. Both parts are asymptotically Gaussian and independent after appropriate centering. Some long rows have completely different cutoffs. This refines the additive [dyadic residue representation](https://github.com/eliottcassidy2000/math/commit/327440d46f1b54b9ae7fbb3d8b8441afeeb2557a), not a bound on prime inputs or on the costs of other algorithms.

## Exact marked row

Number a comparison row by its remaining signed-Pascal depth n (so it has n+1 cells). For j uniform on 0,…,n let R_n=v₂ binom(n,j). Let s₂(n) count its ones, let ℓ be its bit length (ℓ=0 at n=0), and put r_h=n mod 2^h. For every n,

    μ(n) = E R_n = sum_(h=1..ℓ) floor(n/2^h)(2^h−1−r_h)/(n+1)
         = ℓ−s₂(n)+O(1),

with uniform additive error at most 5. To see the exact expression, borrow out of the bottom h bits in subtracting j from n occurs iff j mod 2^h > r_h. Each complete block of 2^h columns contributes 2^h−1−r_h; the last incomplete block contributes zero. To see the error bound, replace the displayed summand by p_h=1−(r_h+1)/2^h. The discarded correction is p_h(r_h+1)/(n+1), whose sum is less than 4 since n+1>2^(ℓ−1). Also sum p_h = ℓ−s₂(n)+n/2^ℓ−1+2^(−ℓ).

Two exact long-row checks: at n=2^m−1 every valuation is zero. At n=2^(m−1) the two endpoints have valuation zero and the other cells have R_n=m−1−v₂(j). For 1≤k≤m−1 there are 2^(k−1) cells of valuation k. Thus at half-log precision one row keeps everything and another of comparable length keeps exponentially little. A row-blind Gaussian cannot allocate row costs uniformly.

## Conditional Gaussian with the row named

At total depth 2^m sample the row with weight n+1 (uniform-cell sampling). With probability 1−o(1) over this choice, the conditional law, at any fixed real x, satisfies

    P((R_n−μ(n))/sqrt(m/2) ≤ x | n) = Φ(x)+o(1),

where equivalently the error converges to zero in probability over the row. Separately (μ(n)−m/2)/sqrt(m/4) converges to a standard normal under the row weights. The centered conditional law tends to the same one for almost all rows, so the two fluctuations are asymptotically independent. This gives Euler's 3m/4 as the sum of two different sources.

**Proof.** First use independent fair column bits for the lowest M=m−ceil(12 log₂ m) bits. An actual uniform j≤n projects within total variation at most 2^M/(n+1) of these fair bits, since the only incomplete block is the last. With row probability 1−o(1), n≥2^m/m². The remaining O(log m) bits change the valuation by at most O(log m), including any terminal condition, and can be dropped at the sqrt(m) scale. The centering discrepancy between μ(n) and the fair-bit mean on the retained block is O(log m).

For fixed n, let B_h denote the borrow out of position h of the fair-bit subtraction. Given the previous borrow b, the probability of a new borrow is (1+b)/2 if the next row digit is 0, and b/2 if it is 1. Its unconditional probability at position h is p_h above. Iterating the two transitions gives, for h<k,

    Cov(B_h,B_k) = 2^(h−k) p_h(1−p_h).

Thus the variance of the low-bit sum is 3 sum_(h≤M) p_h(1−p_h)+O(1). For uniform row bits, the average of p_h(1−p_h) converges in probability to 1/6: approximate p_h uniformly to 2^(−L) by its last L input digits, use variance O(L/m) for the average of the resulting L-dependent bounded sequence, then increase L. The weighted row measure has density bounded by 2 relative to uniform rows, so the same typical-row statement holds. This yields variance m/2+o(m) in the retained block.

For completeness, the conditional CLT follows by independent blocks without any stationarity assumption on n. Leave gaps of ceil(4 log₂ m) column digits between blocks of length floor(m^(1/3)). The centered omitted sum has variance O(number of omitted digits)=o(m) by the covariance bound. At the start of each gap initialize a fresh borrow of zero and use the same bits as the original process through its gap and block. At each bit, with probability one half the outgoing borrow is forced regardless of incoming state. A union bound shows that fresh and original processes agree on all retained blocks with probability 1−O(m^(−3)); each fresh block is a function of a disjoint set of column bits. Even the second-moment difference from failed couplings is o(m), since total absolute error is at most m. The sum of independent centered blocks then has variance m/2+o(m), with individual size o(sqrt(m)), and the independent-array Lindeberg CLT applies.

Finally, under row weights n+1 the bit length is m−O_P(1). The binary digit sum still obeys the fair-coin CLT: approximate the weight 2(n+1)/(2^m+1) uniformly by a function of only the top L digits with error O(2^(−L)); for fixed L the remaining bits stay fair and the top L change the standardized count by o(1). Let L grow after taking the limit. The resulting conditional characteristic functions are bounded by one and converge in probability to the fixed Gaussian characteristic function; multiplying by the row-center characteristic function and averaging gives the stated joint independence.

**Operational consequence.** For a typical marked row use b=μ(n)+u sqrt(m/2)+O(1) to retain a fraction Φ(u) of the correction cells there. If the goal is exact support size, use the named row rather than a rank guessed from its width. The bulk threshold remains useful when no row is marked.

## The contact gate is a second, independent screen

The [mixed-parity contact update](https://github.com/eliottcassidy2000/abstract-structures/commit/589e1a2a83dc97445b64263c2a444153dae0f8b1) makes the low-precision application sharper. In the signed Pascal representation, a cell of coefficient valuation r with parent difference d has no ordering dependence modulo 2^b whenever r+v₂(d)≥b−1 (convention v₂(0)=∞). This follows because reversing the sign changes its weighted contribution by twice the coefficient times d. Low bits of d can therefore screen cells before any additional comparison at that precision. The claim is about direct support once the necessary local residues are available, not about reconstructing residues without evaluating predecessors.

At mod four the screened cells have r=0 and mixed parents. For arbitrary independent fair input parities, the number of these cells in the depth-2^m cone has mean 3^m/2 and variance 3^m/4 **exactly**. At position (t,j) the mixed-parent mark is the linear functional with polynomial z^j(1+z)^(t+1). Distinct cells have distinct nonzero polynomials, since lowest and highest degrees recover j and t. Distinct nonzero binary linear forms are independent in pairs; summing their means and covariances proves the assertion. The marks jointly form a rank-2^m register, since the entire first comparison layer belongs to the odd-coefficient support and its adjacent XORs already span all linear forms that annihilate the constant tape. Thus the number of comparison *marks* cannot be interpreted as the same number of independent bits.

For the **unscaled** anchored prime cone, the raw gap tape has parity 1 in its first position and zero elsewhere (equivalently start at depth one of the prime-value cone). Every mixed-parent mark then lies at j=0, one per row, and every one of those coefficients is odd. The direct mod-four comparison support is exactly 2^m instead of 3^m. This gain does not apply after dividing the bulk gaps by two, and it does not bound any of the marked ordering contributions.
