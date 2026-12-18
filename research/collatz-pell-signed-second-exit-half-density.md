# A second signed Pell update gives an exact half-density split

Continue [Riemann's Pell seam at its first exit](./riemann-pell-signed-collatz-144-joint-exit-law.md). Let J=1+v₂(n), Q=3^(J+1)u², u odd as there. Take one more odd-only update on each rail **after** its first exit from the common valuation-two prefix; each rail retains its own sign. The plus rail now lies below the minus rail on a set of Pell indices of natural density **1/2**, compared with the first-exit density 1/3. There is one isolated tie at the first Pell rung.

## Even J: the reversal persists

Write the first outputs as x=(Q+1)/4 on plus, y=(Q−1)/2 on minus; thus y=2x−1. The next minus exponent is exactly one, with output 3x−2. The next plus exponent is h=v₂(3x+1), giving output (3x+1)/2^h. Because x>1, this is strictly smaller than 3x−2. In fact on each fixed even J the exponent h has the exact distribution 2^(−h), since Q is uniform mod powers of two in the class 3 mod 8 and x is uniform odd. The two outputs satisfy y'=2^h x'−3, not just an inequality.

At n=2 (the 144 rung), the earlier 61 versus 121 becomes 23 versus 181. Here h=3.

## Odd J: one quarter of these rungs reverse at the next step

If the first minus exit takes a≥5 halvings, set k=a−3≥2 and write its output y=(Q−1)/2^(a−2). The plus output is x=2^k y+1. On any fixed odd J and a, y is uniform odd by the marked Pell-coordinate isometry: Q is uniform in 1 mod 8, and conditioning v₂(Q−1)=a−2 leaves its odd quotient uniform.

If k≥3 the next plus numerator equals 4(3·2^(k−2)y+1), of exact valuation two. Its output exceeds the next minus output, which is at most (3y−1)/2. If k=2 (that is, a=5), the next outputs are instead the normalized odd parts of 3y+1 and 3y−1. If y≡1 mod 4 the plus exponent is at least two and the minus exponent exactly one, so order reverses for y>1. If y≡3 mod 4, the reverse valuation pattern preserves the order. The sole exception y=1 forces Q=9 and n=1; then both outputs are 1, occurring at the same update count but not after the same number of ordinary steps. Conditional on odd J, a=5 has density 1/2 and y≡1 mod 4 costs another factor 1/2. Hence this new reversal contributes 1/6 of all Pell indices. Together with the even-J density 1/3 the result is 1/2.

This uses exact amplitudes after aligning the named exit, not just the initial mod-two signature. The density is along the Pell indices, not all Collatz starts. It does not require or prove subsequent descent. Related readouts: [literal seed joins at 144/1440](./collatz-144-1440-actual-seeds-signed-join-and-square-exit.md), [two-arm joins in the chord cap](./chord-cap-collatz-joins-logarithmic-shortcut-threshold.md), and [power-of-two offset matching](./first-25-square-sum-seam-and-beatty-degree-threshold.md).

## A third synchronized odd update: 41/96

Take two updates after the first exit (so the common valuation-two prelude is still excluded from the numbering). The density for plus to lie below minus is **41/96**. The conditional probabilities are 3/4 for even J; on odd J the result occurs with probability 1/2 in the first-exit minus class a=5, with probability 1/8 in class a=7, and otherwise with probability zero.

For even J keep the second plus output p=(3x+1)/2^h, so the second minus output is 2^h p−3. At the third update its numerator is 3·2^h p−10. For h≥2 it has valuation one and the minus stays larger, apart from the impossible small p=1 at h=2 (it would force x=1). For h=1, p is uniform odd: at p≡1 mod 4 the minus next exponent is two and the plus exponent at least two, and minus stays larger for p>3; at p≡3 the plus exponent is one and the minus at least three, so plus becomes larger. This gives (1/2)+(1/2)(1/2)=3/4.

For odd J and k=a−3≥3, the plus numerator on the third update is 9·2^(k−2)y+4. At k=3 or k≥5 the plus value is larger by its positive slope even against the smallest possible total minus valuation. At k=4 compare j=v₂(9y+1) for the plus output with the total minus exponent v₂(9y−3−2^h), h=v₂(3y−1). If j≤2 then h+l>j: at j=1 one has h=1 and l≥1, while at j=2 one has h≥3. If j≥3, h=2, so the two readings are v₂(9y+1) and v₂(9y−7). Their difference in inputs is 8. The plus exponent is higher exactly when j≥4, giving 1/8 of odd y.

For k=2 put u=v₂(3y+1), v=v₂(3y−1). At the third update the plus and minus exponents measured against the common slope 9 are
```
v₂(9y+3+2^u),   v₂(9y−3−2^v).
```
They are always different. On y≡1 mod 4, v=1. For u=2 the plus exponent is at least three and the minus exponent is two; for u≥4 the plus exponent is greater than u and the minus is three. At u=3 the two inputs differ by 16 and both are 0 mod 16, so precisely one exponent is four. The involution y↦−y exchanges both exponents and exchanges the classes y≡1 and y≡3 mod 4. Hence exactly half the odd residues favor a larger plus exponent.

For each fixed finite valuation pattern, when the exponents differ the eventual comparison is governed by the slopes. Any bounded-value exceptions in that pattern have density zero along the Pell indices; exhaust the geometric residue classes by a finite cutoff and then let the omitted mass go to zero. Thus the final density is (1/3)(3/4)+(2/3)[(1/2)(1/2)+(1/8)(1/8)]=41/96. The successive densities 1/3, 1/2, 41/96 are not monotone: the first-exit order cannot be treated as a persistent invariant of this family.
