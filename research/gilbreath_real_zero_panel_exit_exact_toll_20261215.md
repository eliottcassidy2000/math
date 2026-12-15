# When the marked exit survives all folds of a real zero panel

The [actual-prime opposite cones](https://github.com/eliottcassidy2000/abstract-structures/blob/54b7120694233b19da569e507bc74acfca931a8c/abstract-concepts/gilbreath-actual-prime-same-residues-opposite-comparison-cones.md) show that residue colors do not recover real comparisons. A more constrained local test is a run of actual consecutive prime half-gaps even on the entire panel, followed by an odd exit half-gap. On this test one can give an exact winner threshold and find a real pair with the **same exit size and same complete mod-4 input** that falls on opposite sides.

## Threshold and post-crossing cap

Let x be a row of d even panel half-gaps, followed on its right by odd M. Write C_j for the rightmost entry in row j of the absolute-difference triangle built from x alone, for 0<=j<d. Write H_j for the rightmost height at the same depth of the augmented word. Then
```
H_0=M, H_(j+1)=|H_j-C_j|, S_j=C_0+...+C_(j-1).
```
The exit side wins (is the strictly larger parent) for the first j folds exactly when M>S_j, with H_j=M-S_j there. This follows by induction; all C_j are even and all H_j odd, ruling out a tie. Its first loss is therefore the first partial sum exceeding M, not the first comparison of the raw gap with one panel cell. After that first loss at fold k (C_(k-1) is the feed), for every t>=k,
```
H_t <= max(C_(k-1),...,C_(t-1))-1 .
```
At loss the new height is strictly below the even winning feed. Afterward |H-C|<=max(H,C) and odd parity preserves the strict improvement of one against the even ceiling. This bounds the new panel-fed value, not the original source coefficient or any infinite wall.

## Exact consecutive-prime witnesses

At 495377 and 4039669, take nine even half-gaps and the next odd exit of height 15 in each case. Their right-edge feed words and augmented final heights are:
```
start     panel half-gaps                   C_0,...,C_8             total   final
495377    6 6 6 4 6 2 6 4 2                2 2 0 2 0 0 0 0 0          6       9
4039669   6 14 12 4 6 8 6 6 4              4 2 2 0 2 0 4 0 2         16       1
```
The first exit side wins through depth nine; the second wins eight folds and loses at the ninth. In each case the odd exit is a full prime gap of 30.

The following pair starts at 592561 and 1898593, with six even half-gaps and exit half-gap 9. The **complete input words**, including their common raw exit, are equal coordinatewise mod 4. Their parity arrays at all depths coincide. Their even-panel descendant rows also coincide mod 4, since taking absolute differences of even integers does not alter their signed differences modulo 4. The mod-4 identity need not extend to the augmented mixed-parity edge.
```
start     augmented word            panel feeds       augmented right edge
592561    8 6 4 2 4 6 | 9           6 2 0 0 0 0       9 3 1 1 1 1 1
1898593   8 6 4 6 20 6 | 9          6 14 0 12 0 12    9 3 11 11 1 1 11
```
The first exit wins all six folds and ends at 1. The second loses already at fold two, but the terminal height is 11; a terminal peak alone is not evidence that the original exit kept winning.

Replay: sieve the odd primes from 3 through 5,000,000, compute their half-gaps, and for each odd half-gap take the full immediately preceding run of even half-gaps. There are 844 such exits with preceding length at least 6, of which 40 satisfy M>sum C. One of those has length 9 (the first fixture above), none has length greater than 9. The longest completed even run in this scan has length 12 (starts at 241603, exit gap 5). Recompute each C_j by replacing the even panel row by adjacent absolute differences and taking its final entry before the update. Positions in this note are prime values, not indices. This is a finite test on actual consecutive primes, not a bound on the special Gilbreath wall from 2.
