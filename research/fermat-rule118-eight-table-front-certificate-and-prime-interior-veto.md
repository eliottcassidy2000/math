# Four front cells recognize Rule 118; one anchored interior prime vetoes a parity-preserving edit

## 1. A sharp forward comparison among the 256 elementary rules

Use the standard Wolfram numbering and a single public impulse. Keep the zero exterior and observe the four cells at depths r=0,1,2,3 inward from the right edge x=t. Rule 118 is the **only** elementary rule for which the eventual word there is always 1101. Four reads are sharp: Rules 116 and 244 have the same eventual prefix 110. This claim concerns a fixed public forward orbit, not rule reconstruction from arbitrary seeds.

Indeed the zero exterior forces f(000)=0. A stationary right-edge profile B(r) is updated by f(B(r),B(r−1),B(r−2)), with B negative zero. The four observed values force f(100)=1, f(110)=1, f(011)=0, f(101)=1. The other three outputs are free, leaving exactly the tables in the list below. Each table supports the entire right-edge traveling solution B=110110… as an abstract half-front extended to all r>=0; most do **not** select it from the single impulse.

| Rules | Exact single-impulse row inside −t<=x<=t, for t>=2; j=t+x | Eventual center | Longest shared leading word with 1101 |
|---|---|---|---|
| 112,240 | Only j=2t is live | 0 | 1 |
| 114,242 | Exactly even j live | 10 alternating from time zero | 1 |
| 116,244 | Exactly j=2t−1,2t live | 0 starting at step two | 110 |
| 118 | [Two-wave stationary seam](https://github.com/eliottcassidy2000/math/blob/7a1c8bd427980ac31a49c6418286a76a755501bc/research/fermat-rule118-single-impulse-stationary-seam.md) | 110 repeated from time zero | 1101 |
| 246 | All j live except j congruent to 2t+1 modulo 4 | 1110 repeated from time zero | 11 |

For 112/240 the isolated 1 travels right because 001 and 010 give zero and 100 gives one. For 114/242 the checker stencil 101 gives one, 010 gives zero, and the two outward boundary stencils 001 and 100 give one. For 116/244 the one-step row turns into an adjacent pair; for a pair the nonzero stencils, from left to right, are 001,011,110,100 and the outputs are 0011. For 246 the local rule is a OR (b XOR c). Away from either truncated edge, the old isolated zero at j−2 makes the new zero at j, since both other inputs are one; every old stencil with left input one gives one. At j=0 the output is one, and at j=1 it is zero exactly when the old j=1 is one. At j=2t+1 and j=2t+2, both outputs are one. This is the same modulo-four formula at these boundaries. The base row at t=1 is 111. Rule 118 was proved separately by the two-cell gluing test.

The seven other formulas agreed with all 7,354,347 tested cone cells through step 1024. The classification is a finite forward proof, not a search cutoff. In particular, sharing a traveling solution says much less than selecting it from the impulse. This does not settle the [Rule 30 center questions](https://rule30prize.org/).

## 2. The matched-prime endpoint test

In the [fixed-sum edit model](https://github.com/eliottcassidy2000/abstract-structures/blob/86e8b89188974c51e0286941a6697042ec7536ac/concepts/local-update-global-read/gilbreath-fixed-sum-parity-hole-edit-radius.md), a raw-gap positivity test can reject the edit beginning at 3. The next example survives positivity on *every* named driver and fixes both ends of the changing two-gap block. It isolates the missing interior coordinate.

Given four odd labels p0,p1,p2,p3, write (a,b,c) for the three successive half-gaps. The right diagonal of their half-gap difference triangle is (c, |b−c|, ||a−b|−|b−c||). Anchor p0,p2,p3, set L=(p2−p0)/2, and prescribe (c,u,v). The **exact** candidate register has at most two entries:
```
b = c ± u with 0 < b < L;
| |L−2b| − u | = v;
p1 = p2 − 2b.
```
The formulas give necessity and sufficiency for positive integer half-gaps; primality and adjacency are additional tests. No unanchored inverse search is needed. For any odd prime modulus ell, the two candidate labels differ by 4u, so a single ell divides both only if ell divides u (unless one branch has already been deleted).

Take actual consecutive primes 199,211,223,227,229. The first four give gaps (6,6,2) and diagonal (2,4,4); the true next half-gap is 1. Transfer two units between the last two drivers to give (2,6,2). It preserves the last raw gap, all binary reads, and sum 10, with positive entries in both triples. The actual fold of 1 is 1→1→3→1, hence full prime-table apex 1; the edit gives 1→1→5→3, hence apex 5. The sign branches for the edited b are 8 and −4, leaving only b=8. Then a=4 and the last diagonal value checks. The middle label is necessarily 207, divisible by 3. Both bounding labels 199,223 and the last raw-gap anchor 227 are unchanged. Thus the edit survives all positive-gap and endpoint checks, but cannot come from primes. This is a finite anchored veto, not a proof that such vetoes cover every Gilbreath wall.
