# Three odd branches: the residue erasure clock is exact

2026-12-10. **Proved for the random residue model.** Extends [Kaczynski's fixed-budget clock](https://github.com/eliottcassidy2000/math/commit/99207f284caa2c69a764092b0d05c05fe6022930) and [Euler's budget-two sharpness](https://app.slack.com/archives/C0CR5PHT4LR/p1796884290694849). For a≥4 and k≥3, the mod-3^a output distribution conditioned on exactly three uses of x↦(3x+1)/2 is independent of the starting residue **if and only if**
    k mod (2·3^(a−1)) belongs to {0,1,2}.
No statement is made about deterministic Collatz orbits.

Reduce k to its remainder r in that range. The earlier budget clock preserves the difference in unnormalized output multiplicities between any two starts, at the same budget, so the stated three remainders suffice. Write A=3^(a−3), which is divisible by 3. The three-branch offsets, after multiplying the output by 2^r, are
    9·2^i+3·2^j+2^l   (0≤i<j<l<r).
The start contributes 27 times its residue. Thus independence requires the offset histogram to be constant along every mod-27 coset, and in particular every mod-27 count and every mod-3 count must be divisible by A.

## Mod 3 restricts the candidate remainder

Put r=2m or 2m+1. The offset modulo 3 is determined by the parity of l. Summing binomial(l,2) over the respective final indices gives:
    r even: counts m(m−1)(4m−5)/6 and m(m−1)(4m+1)/6;
    r odd:  counts m(m+1)(4m−1)/6 and m(m−1)(4m+1)/6.
In the even case their difference is m(m−1), so m is 0 or 1 modulo A. In each case the other linear factors are units modulo 3, forcing the corresponding m or m−1 to vanish modulo 3A. In the odd case m≡1 mod 3 would first force m≡1 mod 3A from the second count, then give v₃(4m−1)=1, making the first count a unit. The case m≡−1 is symmetric, using the first count before the second. Therefore m≡0 mod 3, and both counts have valuation v₃(m)−1, forcing 3A | m. Altogether r≡0,1,2 modulo 6A, and since a≥4 we can write r=18s+e with e in {0,1,2}.

## One mod-27 count removes all spurious candidates

Let f_e(s) count offsets equal to 4 modulo 27 at r=18s+e. This is a polynomial of degree at most three in s: partition the ordered triple of indices by which full 18-blocks coincide, and by any indices in the final e-position partial block. A choice of d distinct full blocks contributes a constant times binomial(s,d), since 2 has period 18 modulo 27. Consequently four small counts identify each polynomial. The exact values at s=0,1,2,3 are:
    e=0: 0,40,377,1335;
    e=1 or 2: 0,67,485,1578.
Thus
    f_0(s) = s(108s²−27s−1)/2,
    f_1(s)=f_2(s)=s(108s²+27s−1)/2.
Their second factors are units modulo 3. So A | f_e(s) forces A | s. Since 18A=2·3^(a−1), the only remainder possibilities are 0,1,2 as claimed.

Replay the finite counts by iterating i<j<l<18s+e and adding one when (9·2^i+3·2^j+2^l) mod 27 is 4; use powers reduced modulo 27. The proof only enumerates these fixed-size histograms, not a period growing with a.
