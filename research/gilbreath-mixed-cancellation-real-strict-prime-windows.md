# Every zero-mixed rank occurs on strict consecutive prime gaps at width eight

The [frozen zero-mixed theorem](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md) gives possible single ranks 0, 1, 2 when mixed fourth-bit rank is zero, and different frozen minimum negative-sign costs. All three rank possibilities occur on actual consecutive-prime windows **without any comparison ties**. Below are the first for each rank, with the nine consecutive primes verified by trial division across the entire listed interval:
```
single rank 0   38461–38603    gaps 40 42 14 4 6 2 24 10
single rank 1   45161–45263    gaps 18 2 10 6 36 14 12 4
single rank 2  133843–133979   gaps 10 20 4 42 30 14 4 12
```
For instance the rank-zero list of primes is 38461, 38501, 38543, 38557, 38561, 38567, 38569, 38593, 38603. The comparison sign strings, taking right-minus-left and numbering the gap row zero, are
```
+--+-+- / +--++- / ---+- / +-+- / ++- / +- / -
```
Every mod-four-invisible downstream count is exactly zero, so toggling any subset of those gates leaves the integer coefficient row unchanged. This certifies a strict *reference*, not realizability of those edits by changing primes.

## A real-prime price table

Among the 1,270,599 nine-prime windows ending below 20,000,000, the strict zero-mixed ranks 0, 1, 2 occur respectively **3,323; 3,882; 1,111** times. The least numbers of minority signs among each class are **9, 7, 7**, versus the frozen minima **5, 4, 3**. Global sign complementation is allowed in the minority count and does not change the response ranks.
```
rank 0   2526763–2526889    gaps 18 6 40 20 4 18 14 6
rank 1  16088531–16088713   gaps 18 8 4 2 66 34 30 20
rank 2  10236673–10236803   gaps 10 14 22 48 2 4 8 22
```

## Simple replay of the rank test

Let s(u,i) be the sign at gate (u,i), with comparisons strict. First require s(6,0)=−s(6,1). Set l=s(6,0)s(5,0) and r=s(6,1)s(5,2). The four-term list
```
(l s(4,0), l s(4,1), r s(4,2), r s(4,3))
```
must alternate. These tests are necessary and sufficient for mixed rank zero: they cancel the invisible downstream entries at heights 5 and 3, and the remaining higher invisible entries are zero from adjoining zeros. In the last step at height 1 only the pairs descending from positions 0 and 4 in the preceding even Pascal row can survive. Thus the single rank is [s(2,0)=s(2,1)]+[s(2,4)=s(2,5)]. This is the backward Pascal argument from the frozen theorem with P=8; it leaves untouched the signs on empty paths.

Sieve primes up to the stated cutoff, take each window of nine, and form the seven comparison rows using absolute differences; skip the window if any comparison ties. Apply the test, then count the smaller of the numbers of + and − signs. The finite occurrence counts and minority minima are only for this interval. These interior apertures do not concern the actual Gilbreath apex anchored at 2.
