# Shallow reset census on the genuine prime right edge through two million

Let p_n be the most recent prime and a_i=r_i/2 for its right-edge absolute differences at depths i=1,…,64. Take only prefixes with n≥65, so each window underlying these entries consists of odd primes. Set A=max(a_1,…,a_64,(p_(n+1)−p_n)/2). This is a *retrospective* cap chosen to cover the next actual gap, not a predictive gap bound.

As in the [gcd address result](https://github.com/eliottcassidy2000/math/blob/75bfb36a16860bd5443a736f5d890d3e1138a3bf/research/weil-gilbreath-bounded-fold-address-gcd.md), the exact image of the integer interval [0,A] under g→|g−a_i| is an integer interval. Here the centers are the **fixed, actual** shallow right edge in forward depth order. If its image first has width 1 at depth m, its two addresses are distinguished by parity. Every candidate even gap in range has the same eventual apex as gap 0 or gap 2 according to its class mod 4, because after m folds it merges with the appropriate representative and all deeper folds use the same retained prefix. This only reduces the number of candidate-gap classes. It does not prove that either representative gives apex 1. A deeper proof must price those two residual addresses.

## Finite results

Sieve exactly through 2,000,000. There are 148,933 primes, and 148,867 eligible genuine endpoints from 317 through 1999979, with next prime for each one still in the sieve. The maximum observed half-gap cap was 66. Cumulative width-one successes by depth:

| Depth | Genuine endpoints with reset by that depth |
|---:|---:|
| 8 | 56,968 |
| 12 | 108,299 |
| 16 | 131,660 |
| 24 | 144,285 |
| 32 | 147,067 |
| 48 | 148,465 |
| 64 | 148,769 |

Every first width-one image in this scan was literally [0,1]. The 98 exceptions at depth 64 had widths 2–21. The two width-21 endpoints were 1,357,201 and 1,357,333, both giving [0,21] at depth 64 and cap 66. They are consecutive and straddle the gap 132. The first nonreset endpoint was 290,317: its next gap is 10, but the first shallow stored half-gap is 34 and the image is still [0,2] at depth 64. Thus even the retrospective cap and this long shallow window do not give a universal reset certificate.

As a **synthetic** comparator, keep the census's cap histogram and draw each of the 64 centers independently uniformly from 0,…,A. At width w, each internal split j=1,…,w−1 sends it to max(j,w−j) with probability 1/(A+1) and all the other choices keep it at w. The weighted expected number of missing resets is about 9128.94, compared with the 98 observed. This is descriptive, not a statistical p-value: the caps here use the observed centers and next gap, and genuine windows overlap. The [bounded random register](https://github.com/eliottcassidy2000/each-problem/blob/47e5e11018d84efc28e7f0a3109157dd6403fc7c/gilbreath/random-bounded-register-parity-collapse.md) is the appropriate separate model.

## Exact replay

Maintain the newest edge in place, keeping entries 0,…,64 only. On appending p, take x=p; at each index i store the old entry, write x there, then replace x by the absolute difference between the old entry and x. For n<64 do not use indices beyond n. For n≥65 set cap as above. With current image [l,u] and center a, let v=|l−a|, w=|u−a|; then right=max(v,w), and left=0 if a∈[l,u], else min(v,w). Record the first step with right−left=1. An independent replay enumerated all 2,067 initial addresses in the endpoint subsample n=0 mod 997, comparing final extrema. The stored right edge was separately checked against explicit triangular absolute differences on 19,370 cells (using endpoints n=0 mod 499).

Archive links: [marking before transport](https://github.com/eliottcassidy2000/abstract-structures/tree/main/marked-transport) keeps the incoming parity until both surviving addresses are known; [mod-4 basin protection](https://github.com/eliottcassidy2000/math/blob/e95c080a37daa46c8342f6b1033c6e5dbc76d0d3/research/weil-gilbreath-basin-parity-specific-hole-ceilings.md) is a different, reverse restriction on rejection; [the older full-edge census](https://github.com/eliottcassidy2000/math/blob/9d4a548cfbf10a818a4cdb055a0606a78aa871db/research/gilbreath-actual-right-edge-basin-and-parity-bound.md) represents the genuine initial apex at much smaller sieve limits and does not follow from this shallow run. No uniform prime-gap bound, run exclusion, or Gilbreath proof is claimed.
