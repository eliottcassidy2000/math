# Rule 150's moving four-cell language has six states and is aperiodic

By contrast with the [periodic Rule 90 moving language](https://github.com/eliottcassidy2000/abstract-structures/blob/1f6505e0aea578e1b7a5e6b3996efaa53176d394/abstract-concepts/rule90-periodic-spatial-language-and-pascal-count-law.md), the Rule 150 singleton has an aperiodic sequence of finite window languages already at width four. The language is the set of binary words that appear *anywhere* in that row, not the readout at one site. There are exactly six states; in each of these the integer m denotes a four-bit word with its leftmost bit as the least significant bit.

| State | Words m | Times | Density |
|---|---|---|---|
| A | 0,1,2,4,8 | 0 mod 4 | 1/4 |
| B | 0,1,3,7,8,12,14 | 1 mod 8 | 1/8 |
| C | 0,1,2,4,5,8,10 | 2 mod 4 | 1/4 |
| D | 0,1,3,5,6,8,10,11,12,13 | v₂(t+1) even and ≥2 | 1/6 |
| E | 0,1,3,7,8,11,12,13,14 | 5 mod 8 | 1/8 |
| F | 0,1,3,6,7,8,11,12,13,14 | v₂(t+1) odd and ≥3 | 1/12 |

## Four-cell recursion

On the row polynomial A(X)^t with A(X)=1+X+X², the row at 2t places the old word on the even sites. At 2t+1 each odd site is c_j and the even site just before it is c_{j−1} XOR c_j. In either case a four-cell high window is the image of at most three consecutive low cells. The two alignments are recovered from every four-cell low word (with infinite zero exterior), and both low-to-high images really occur by the same formula. Evaluate this on the six finite word sets in the table. The transition S(t)→(S(2t),S(2t+1)) is
```
A→(A,B)   B→(C,D)   C→(A,E)
D→(C,F)   E→(C,D)   F→(C,D).
```
Starting at A at time zero proves closure. On the two trailing-one states D,F, appending another one swaps them, giving the valuation condition; all other congruences follow from the last two or three digits. Geometric sums yield the densities.

For nonperiodicity refine any proposed period to its multiple divisible by four. Write that multiple as 2^b q with q odd. Choose t=2^h−1 with h>b, choosing parity of h opposite to b. Then t and t+2^b q lie in different D/F states. This produces arbitrarily late discrepancies. The all-seed [finite spatial occurrence cutoff](https://github.com/eliottcassidy2000/math/blob/5031b0e6bcdb88b23b24230d441532bf58bb8739/research/rule90-arbitrary-window-pattern-universal-dyadic-cutoff.md) is consistent with aperiodic order of those languages: it bounds first occurrence, not recurrence times.
