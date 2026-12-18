# From uniform traces to uniform matrices: exact marked-return census

The [uniform trace census](./hardy-tournament-clock-lucas-first-return-trace-distribution.md) does not sample a uniform determinant-one transfer. Fix the marked coordinate line and sample uniformly from SL₂(Z/ℓ^h). Let t be the trace, k the truncated valuation min(h,v_ℓ(M_21)), and R_k(t) the number of roots of a²−ta+1 modulo ℓ^k, with R_0=1. Then the exact joint counts are

    k<h:  (ℓ−1) ℓ^(2h−k−1) R_k(t),
    k=h:  ℓ^h R_h(t).

To prove this write the matrix as [[a,b],[c,t−a]]. For c of exact valuation k<h, the equation bc=a(t−a)−1 admits ℓ^k solutions b precisely when a reduces to a root modulo ℓ^k. The roots lift to ℓ^(h−k) choices of a, and there are (ℓ−1)ℓ^(h−k−1) choices of c. For c=0 the determinant requires a root modulo ℓ^h and b is free. Combining these counts with the [Lucas valuation ladder](./tournament-clock-prime-power-return-exact-lucas-lifting.md) gives the whole distribution of returns without enumerating matrices.

For odd ℓ the root count is the square-root count of t²−4, by completing the square. More explicitly it is ℓ^floor(k/2) if the discriminant vanishes mod ℓ^k; otherwise it is 2ℓ^(δ/2) if its valuation δ is even and its unit part is a square, and zero otherwise. For ℓ=2, k≥1 gives no root if t is odd; if t is even it reduces to the square-root count of (t/2)²−1 mod 2^k by shifting a.

## Fraction attaining the longest possible return

Using the [maximizing trace classes](./littlewood-tournament-clock-prime-power-longest-marked-return.md), the exact probability of a longest return is:

| Prime / precision | Maximum return | Probability under uniform SL₂ |
| --- | ---: | ---: |
| ℓ≥5, all h≥1 | ℓ^h | 2/(ℓ+1) |
| ℓ=3, h=1 | 3 | 1/2 |
| ℓ=3, h≥2 | 3^h | 1/3 |
| ℓ=2, h=1 | 3 | 1/3 |
| ℓ=2, h≥2 | 2^h | 1/6 |

In particular no probability decays with added precision once past the first digit. For k=0 the count per trace is constant, namely (ℓ−1)ℓ^(2h−1). The group has ℓ^(3h−2)(ℓ²−1) elements: count a nonzero first column and its determinant-one partners over the residue field, then lift each digit with one nondegenerate linear determinant constraint. For ℓ≥5 there are 2ℓ^(h−1) maximizing traces with unit marked entry; for ℓ=3,h≥2 there are 4·3^(h−2); for ℓ=2,h≥2 there are 2^(h−2). At the binary residue level the sole maximizing trace is odd; at the ternary residue level it is either repeated-root trace. This samples the full modular group, not products drawn from any particular positive mass distribution.
