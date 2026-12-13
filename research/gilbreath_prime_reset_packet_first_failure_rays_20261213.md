# Prime reset packets: persistence and the first returning orange ray

The [span-86 fastest reset](https://github.com/eliottcassidy2000/math/commit/3feb5247d18636d7be99ab5e7a6e96000ab4d2c7) and [sustained span-78 driver](https://github.com/eliottcassidy2000/math/commit/666e1efd39f96e2cd902861a7c6817f435af6bd2) identify where an actual prime packet first becomes binary. Keep two marks: the first half-gap **starting at** the packet prime P, and the half-gap immediately to its left **ending at** P. The five driver steps reset the latter. They do not assert that either column stays binary. Compare [Hardy's cooling condition](https://github.com/eliottcassidy2000/math/commit/e5e732db07d57a93bf7cbc533ef6d8a76995f12a) and the older [integer winner-path marks](https://github.com/eliottcassidy2000/math/commit/ec14ffb7c7dca5a0da1f2b9d5c5f01c702db936f).

## Exact fastest ray when a driver breaks

At row s, let column i take a value H≥2, with r binary cells immediately to its left. For d=1,…,r, let b_d be the binary apex of the length-d interval [i−d,i−1] in row s: an ordinary Pascal XOR with coefficients from row d−1. At location (i−d,s+d) the value is
\[
 H-\sum_{j=1}^d b_j
\]
as long as the pulse stays at least 2 (in particular for all d≤min(r,H−2)). The left sibling at step d has exactly the indicated binary cone, avoiding i; the right sibling is the previous pulse value. Thus absolute subtraction takes the displayed branch, and the first-arrival value is independent of all later right-boundary samples. Causality also says a top packet beginning at column i cannot affect column 0 earlier than row i. In particular the full-prefix cooling at row 146 in the span-78 replay cannot be caused at the fixed wall by the packet at column 766,532.

At P=2,201,051, row 14 is the first break after the reset in the column **starting at** P: height 14. At that row its twelve immediate left neighbors, in increasing prime order, are (0,1,1,1,0,1,0,1,0,0,1,1), so the opposite staircase is genuinely safe just before impact. The twelve successive marked losses are (1,0,1,0,0,1,1,0,0,0,1,1). Along the initial failure ray the heights are
\[
 14,13,13,12,12,12,11,10,10,10,10,9,8.
\]
The height 13 is at row 15 in the gap starting at 2,201,039 (ending at P); height 8 is at row 26 in the gap starting at 2,200,873. Thus a real fastest reset, followed by a binary interval that has spread on its left, can lose that interval again at maximal causal speed. It is not a global obstruction to other cooling mechanisms.

## Census through 30,000,000

Sieve from prime 3 and check the five named half-gap patterns at cap 32. Replay every full occurrence with enough continuation for 2,048 cuts. In the table a row number is the first height ≥2 at depth at least 5, with repetitions preserved; >2048 means no observed failure in the window.

| final half-gaps | count | break in gap starting at P | break in gap ending at P |
|---|---:|---|---|
| (2,1) | 7 | 5×4, 6×2, 8 | 6×4, 7×2, 9 |
| (2,3) | 10 | 5×6, 6,7,11,25 | 6×6, 7,8,12,44 |
| (2,9) | 2 | 5, >2048 | 6, >2048 |
| (6,5) | 2 | 5,11 | 6,12 |
| (6,9) | 1 | 14 | 15 |

In particular 14 of the 22 reset outputs fail on the very next row (depth 6). Even fixing all five packet gaps and the gap immediately before them does not fix persistence: starts 2,709,611 and 23,072,681 both have half-gaps (5,16,8,4,2,3) when preceded by that last gap, but their outputs first fail at rows 6 and 12. The bounded scan gives witnesses of failure and survival, not a prime probability estimate.

**Replay:** for each matching start index i in the half-gap tape, take a slice from i−65 through i+2049 inclusive. At each step replace x by the sequence of |x_(j+1)−x_j|, recording the two marked columns and the cells of the stated ray. Record the first t≥5 with height ≥2 in each marked column. The one-step induction gives the same ray heights without using right-boundary data after time 14.
