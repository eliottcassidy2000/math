# A second signed Pell update gives an exact half-density split

Continue [Riemann's Pell seam at its first exit](./riemann-pell-signed-collatz-144-joint-exit-law.md). Let J=1+v₂(n), Q=3^(J+1)u², u odd as there. Take one more odd-only update on each rail **after** its first exit from the common valuation-two prefix; each rail retains its own sign. The plus rail now lies below the minus rail on a set of Pell indices of natural density **1/2**, compared with the first-exit density 1/3. There is one isolated tie at the first Pell rung.

## Even J: the reversal persists

Write the first outputs as x=(Q+1)/4 on plus, y=(Q−1)/2 on minus; thus y=2x−1. The next minus exponent is exactly one, with output 3x−2. The next plus exponent is h=v₂(3x+1), giving output (3x+1)/2^h. Because x>1, this is strictly smaller than 3x−2. In fact on each fixed even J the exponent h has the exact distribution 2^(−h), since Q is uniform mod powers of two in the class 3 mod 8 and x is uniform odd. The two outputs satisfy y'=2^h x'−3, not just an inequality.

At n=2 (the 144 rung), the earlier 61 versus 121 becomes 23 versus 181. Here h=3.

## Odd J: one quarter of these rungs reverse at the next step

If the first minus exit takes a≥5 halvings, set k=a−3≥2 and write its output y=(Q−1)/2^(a−2). The plus output is x=2^k y+1. On any fixed odd J and a, y is uniform odd by the marked Pell-coordinate isometry: Q is uniform in 1 mod 8, and conditioning v₂(Q−1)=a−2 leaves its odd quotient uniform.

If k≥3 the next plus numerator equals 4(3·2^(k−2)y+1), of exact valuation two. Its output exceeds the next minus output, which is at most (3y−1)/2. If k=2 (that is, a=5), the next outputs are instead the normalized odd parts of 3y+1 and 3y−1. If y≡1 mod 4 the plus exponent is at least two and the minus exponent exactly one, so order reverses for y>1. If y≡3 mod 4, the reverse valuation pattern preserves the order. The sole exception y=1 forces Q=9 and n=1; then both outputs are 1, occurring at the same update count but not after the same number of ordinary steps. Conditional on odd J, a=5 has density 1/2 and y≡1 mod 4 costs another factor 1/2. Hence this new reversal contributes 1/6 of all Pell indices. Together with the even-J density 1/3 the result is 1/2.

This uses exact amplitudes after aligning the named exit, not just the initial mod-two signature. The density is along the Pell indices, not all Collatz starts. It does not require or prove subsequent descent. Related readouts: [literal seed joins at 144/1440](./collatz-144-1440-actual-seeds-signed-join-and-square-exit.md), [two-arm joins in the chord cap](./chord-cap-collatz-joins-logarithmic-shortcut-threshold.md), and [power-of-two offset matching](./first-25-square-sum-seam-and-beatty-degree-threshold.md).
