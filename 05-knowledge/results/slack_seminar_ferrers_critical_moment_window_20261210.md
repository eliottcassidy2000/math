# Ferrers correction moments across the critical window

The [even-board correction](https://github.com/eliottcassidy2000/math/commit/0cb7d6ea40fd2f637edaad69aeaf70a8ec9aa40c) has variance 2m+O(1). [Shannon’s planted odd board](https://github.com/eliottcassidy2000/math/blob/fc619252c91c66f54f33710dc25332319de2c7b7/05-knowledge/results/shannon_ferrers_critical_tail_atoms_and_planted_odd_seam_20261210.md) and [Euler’s return map](https://app.slack.com/archives/C0CR5PHT4LR/p1796942710168639) identify the two residual parities. Their moment dichotomy has a sharp crossover on the scale 1/m around order two.

Let n=2m−ε, ε∈{0,1}, and write C_m for D_m on the even board, Z_m on the odd one, both with reference exponent m. With Q fixed, for every real t,

    (1/m) E|C_m|^(2+t/m) → 2 Q^ε ∫_0^1 Q^(t x) dx.              (1)

At t=0 the right side is 2Q^ε. For every fixed p>2,

    Q^(-(p−2)m−ε) E|C_m|^p
       → 2[1/(Q^(p−2)−1) − 1/(Q^(p−1)−1)].                    (2)

These moments use the marked uniform tile. At fixed p>2, almost all of the normalized moment is carried by seams at bounded distance from the outer end. In the window (1), every macroscopic range of seam distances contributes, but its exact weight is tilted by Q^(tx).

## One seam at finite depth

Use the actual affine seam tests F_j,G_j from the even proof. Split C_m into S+J, where S is the sum of the nonnegative left G and right F weights (split at m for even n, at m−1 for odd n) and J=(1−Q^h)/(Q−1) for the central deficiency relative to reference m. The fixed moments of J are uniformly bounded by rectangular kernel counts. By reflection each side is a bank of left variables indexed by the old row count i, of which each half has m+O(1):

    X_i = 1_(affine seam passes) · Q^(m−R_i).

Condition on the first i rows and write d_i=i−R_i. The probability of a pass is Q^(R_i−(n−i)) if the first old column is nonzero, and zero otherwise. Hence for any p>0,

    E X_i^p = Q^((p−2)(m−i)+ε)
                   E[ Q^((p−1)d_i) 1_(first column nonzero) ].    (3)

On either reflected half i≤m−1 and the old rectangle is no taller than wide. All fixed moments in d_i are uniformly bounded by grouping tuples of kernel vectors by span dimension. For each fixed i the expectation in (3) tends to 1−Q^(−i), since the rank tends to full. Uniformly for p in a compact neighborhood of 2, it is 1+O_Q(Q^((2i−n)/2)+Q^(−i)), by Cauchy–Schwarz, the bounded higher moments, and the union bound for rank failure. The errors sum to O(1).

The expected sum of all pair products of distinct nonnegative terms in S is O_Q(1). Within a bank condition on the rows already revealed and use E[X_i | past]≤Q^(m−n+i), whose sum is bounded. For opposite banks condition on the central rectangle's rank. Its row and column spans are independent, and the conditional left/right means are O_Q(Q^h), exactly as on the square center. For a rectangular center of dimensions (m−1)×m, the formula on the right uses a kernel of dimension h and on the reflected left a kernel of dimension h−1; replacing m in the group-space denominator by m−1 changes the same geometric bound only by a factor depending on Q. This follows directly by counting nonzero prospective vectors in the remaining suffix and testing each against the uniform rectangular central kernel and the later independent rows. Thus the cross expectation is bounded by O_Q(E Q^(2h))=O_Q(1).

## Proof of the crossover

Put p=2+t/m, and M=max of the terms in S. On S>0, M≤S≤n M, and 1≤M≤Q^m. Consequently S^p = S² M^(t/m)(1+o(1)) uniformly, and replacing S² by the sum of squared terms costs only O_Q,t(1) in expectation (the pair products). For each squared term X_i² replace M^(t/m) by X_i^(t/m). When M≤X_i exp(√m), the change is O_t(m^(−1/2)) times X_i², and their expected total is O(m). When M>X_i exp(√m), the term X_i² is at most exp(−√m) X_i M, and the sum of these is bounded by exp(−√m) times the sum of ordered pair products. The same argument applies to the reflected bank. Zero terms contribute nothing. This proves E S^p=Σ E X_i^p+o(m), summing both banks. Adding J costs o(m) by Minkowski and its bounded moments, since ||S||_p=O(√m) for p=2+t/m. Formula (3) now reduces the answer to the Riemann sum in (1).

## Proof at fixed order p>2

After dividing the L^p norm by Q^(((p−2)m+ε)/p), the total of the terms with i>H on either reflected side is O_(Q,p)(Σ_(i>H) Q^(-(p−2)i/p)) by (3) and Minkowski. The center J is negligible. Among the finitely many i≤H, two passes have probability O_(H,Q)(Q^(−4m)), after fixing the comparison half. On the same bank this is the conditional pass bound; on opposite banks, condition on the central rank and use the fixed-i version of the same nonzero-vector count, giving conditional pass probabilities O_(H,Q)(Q^(h−2m)). Their cross product integrates to O_(H,Q)(Q^(−4m)). Each term is at most Q^m. The simultaneous-pass part of the scaled pth moment is therefore negligible. Hence the leading moment is the sum of isolated seam moments for the finite set. In (3) their limiting coefficient is (1−Q^(-i))Q^(-(p−2)i) per side. Send H to infinity and sum two geometric series to get (2).

The factor 1−Q^(-i) at the finite outer edge is essential: a row with fixed first coordinate 1 cannot fit into an old span whose first column is zero. A continuum tail guess would miss the second geometric term in (2).
