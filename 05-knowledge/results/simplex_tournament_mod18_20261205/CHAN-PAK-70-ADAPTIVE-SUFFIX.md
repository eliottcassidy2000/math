# A count-only repair crosses the terminal-9 gap; full address repair is impossible by suffixes

Continue the [electrical 70 and aligned p/7p rail](ELECTRICAL-FANO-70-CHAN-PAK.md). After the first shared zero the count ratio is 7 but the shifted addresses have Y=7X+6, with X≥43.

## No append-only address reset, even with different lengths

A fixed current shifted address X has descendants after m additional bits in the closed integer interval [2^m(X−1)+1,2^m X]. Allow arbitrary, even address-dependent continuations on the two words, of lengths m and n. If n=m, the new discrepancy is 6·2^m−d_y+7d_x≥5·2^m+1, because 0≤d_y≤2^m−1. If n>m, the lower endpoint for the Y-descendants exceeds seven times the upper endpoint for the X-descendants. If n<m, the upper endpoint 2^n(7X+6) is less than the lower endpoint 7·2^m(X−1)+7 for X≥3. So in all cases the shifted-address ratio **cannot** be restored by appending bits alone. A rule that insists on both registers would need a structural edit other than a suffix.

After the first zero the two address parities still agree. On either fixed parity, the count gained by a fixed suffix is affine in the current shifted address, with slope equal to the sum of 2^(j−1) over its zero positions j. Thus if two fixed suffixes preserve the exact 7 ratio of counts uniformly over infinitely many such addresses, their zero positions must coincide (trailing ones do not affect that condition). A common zero now increases the discrepancy in counts, as proved in the parent note. Therefore the fixed-count template cannot continue uniformly even without an address equality requirement if it uses a further zero. An adaptive **count-only** selector does not face the same exact obstruction.

## A concrete count-only recovery in the fourth prime final-digit class

At b=1, words 101010 and 100110010 give 31 and 217. Append respectively

    000100010010
    010111110010

and the final words are

    101010000100010010
    100110010010111110010.

Starting at x=0,H=1, append a bit t by adding x+(x mod 2) to H if t=0, then set x=2x+t. The two final (x,H) pairs are

    (172306, 123499)
    (1254898, 864493).

Trial division through 351 certifies 123499 is prime, and 864493=7·123499. Both words begin 1 and end 0, so the witnesses are strong tournaments. This gives exact simultaneous p and 7p in the final-digit 9 class missed by the fixed ray, whose other prime classes already have 31, 53 and 97. The shifted addresses still differ from the 7 ratio by 48750, exactly as the impossibility theorem predicts; the count ratio survives nevertheless. These are existence witnesses, not a single arc flip between the two words or a proof for all primes.
