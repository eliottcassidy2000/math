# Complete raw rim blocks have at most one nonunit Smith pair

Specialize the [raw rim rank-two clock](https://github.com/eliottcassidy2000/math/commit/49516a0f5c8d9e9fc61b606912cf907bfc28b9c3) and [Gauss's one-border envelope](https://github.com/eliottcassidy2000/math/commit/35b1a9f58a897333be939a154e641cd8b1c5e257) to the actual transitive left anchors. Choose m of them, specifically the first m right-rim doubling depths, put P=2^m, and take n consecutive right vertices starting at time b beyond the anchors. For n=Pℓ:

- If m is odd, the entire signed skew matrix has only unit nonzero Smith factors, exactly n+m−1 of them.
- If m is even, it has n+m−2 unit Smith factors and one final pair |α+ℓβ(b)|, |α+ℓβ(b)|, where α=±1 and β(b) is divisible by 2P. This pair never vanishes at an integer ℓ (the integer is odd). The signs of α and β depend on anchor order and sign conventions, not the pair.

Let T_l be the transitive signed skew form on l vertices. Every even-order principal submatrix of a transitive form is unimodular (and has Pfaffian ±1). At n=Pℓ the residual chart is the original transitive anchor matrix plus ℓ times an alternating perturbation confined to the first anchor row/column. The frozen core T_(m−1) is invertible over Z when m is odd; exactly m−1 anchor factors must be units. When m is even, an even principal submatrix of size m−2 in the frozen core is unimodular. Eliminating it leaves a single alternating pair, whose entry equals the full anchor Pfaffian up to sign. Expand along the first anchor to get the affine form, with constant unit. This proves the integral classification, including the dyadic prime.

## Which start phases see odd-prime divisibility?

Use alternating-time signs z_j(t)=(−1)^t x_j(t) in absolute time (changing all signs leaves the area unchanged). For j≥2 set H_j(b)=∑_(b≤t<b+2^(j−1)) z_j(t). Since z_1=c=±1 is constant, the full-block (1,j) area is
```
E_(1,j)(b)= −c P H_j(b).
```
Indeed, over one 2^j block the half-areas cancel and the cross term is −2 times the constant-coordinate half-sum times H_j; over the P-block repeat P/2^j times, with zero cross terms for completed smaller blocks. The expansion coefficient β is a sum of these areas weighted by fixed signs (the Pfaffian cofactors of the transitive core). Each H_j is even. Shifting the starting phase by one changes H_j by −2z_j(b), so the increments of β(b)/(2P), over the whole phase cycle, are all sums of m−1 independent fair sign coordinates, with fixed sign weights. This independence here describes the histogram over a *uniform start phase*, not independence between adjacent deterministic phases. It follows because the m pivot bits encode the whole time phase, and multiplication by the parity sign is a bijection on the other m−1 coordinates after fixing the first coordinate.

In particular β(b)/(2P) alternates parity when m is even. At every odd prime p at least half the increments are nonzero mod p: fix all but one sign and the two sums differ by 2. Every nonzero increment joins neighboring phases at least one of which has β(b) nonzero mod p, so at least P/4 starting phases have unit slope at p. On each such phase, exactly one block-counter residue class modulo p^h has paired valuation ≥h. At other phases the pair is always a p-unit. For finitely many primes the conditions on the block counter combine exactly by CRT; on uniform block counters the operative truncated geometric valuation coordinates are independent. This is a scalar exact local law, not Haar on an alternating matrix chart.

## Away from whole blocks

For arbitrary even n, put s=min(m,v_2(n)), using v_2(0)=+∞. Among anchors 2 through s every pair's complete area over n columns vanishes, since n is a multiple of their periods and the half-period cancellation applies. A transitive core on s−1 anchors survives, forcing at least 2 floor((s−1)/2) extra unit factors beyond the n wing factors. The off-phase profile above this guaranteed unit region is not classified here.

For one sign convention (anchors in depth order with transitive upper entries +1; positive live rim sign), starting at b=0 the m=2,4,6 slopes are 0, −96, −896 respectively; at b=1 they are 8, −64, −768. Direct prefix recurrence determines every phase slope for these small examples.
