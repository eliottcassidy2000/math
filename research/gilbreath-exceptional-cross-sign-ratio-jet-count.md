# The exceptional cross-sign lift has only one free tail

Fix a magnitude u in (0,1), and fix the distinct finite first occupied sites R<s of the positive numerator and denominator of a rank-zero ratio. Keep only the first n sites of its reduced ledger, with n≥s+2. Among ratios that also admit the exceptional negative rank-zero lift, there are exactly
```
1 + 3*2^(n-s-2)
```
such jets. These are also the number of distinct truncations of the log of the analytic ratio through degree 2^(n-1): a common ledger prefix gives a common truncation, and the sharp first-site test says any different ledger prefix is detected.

Derive this from the [exact first-run rule](https://github.com/eliottcassidy2000/math/blob/02d038b89df95ddd9a682b57be9ea3e1ce8db47b/research/gilbreath-rank-zero-cross-sign-exact-runs.md). Its third case (two finite initial runs and synchronized tails) produces just one *whole function* for these starting sites. The negative witnesses are the two rays, so the positive ratio is (1+u z^(2^R))/(1+u z^(2^s)). In fact the same function already lies in the second case: use positive denominator the ray from s and positive numerator a singleton at R followed by the ray from s+1. All factors beyond s cancel. Hence only two families are needed in the analytic quotient:

1. Numerator ray from R, denominator either the ray from s or a singleton at s with site s+1 absent and arbitrary remaining bits. At every site after the starts, the numerator bit is fixed. If its plus factor is not visible, the denominator must have an equal canceling factor; otherwise the ledger explicitly records whether the denominator bit is present. The denominator prefix is uniquely readable, giving 1+2^(n-s-2).
2. Denominator ray from s, numerator singleton at R through s, arbitrary thereafter. The same reasoning with the sides exchanged makes the numerator prefix uniquely readable, giving 2^(n-s-1).

The families are disjoint already at R+1≤s: the numerator lies on its original diagonal in family 1, and the corresponding occupied bit is absent in family 2. It cannot cancel there because the first sites are unequal. Thus the nominal synchronized two-tail family adds no entropy at all beyond a single member of a one-tail family. This counts whole synthetic functions up to an exact jet, not collision roots or prime tapes.
