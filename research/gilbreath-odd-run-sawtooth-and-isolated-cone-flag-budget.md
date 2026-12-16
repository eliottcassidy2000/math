# Odd runs force named flags inside an isolated Gilbreath parity cone

This is a deterministic lower bound on *comparison flags*, not an upper bound on runs. It complements the [small-height isolated-flag classification](https://github.com/eliottcassidy2000/math/blob/01f5bdef6091ba58cc126102246fe0c5d4dd7f66/research/gilbreath-isolated-visible-flag-interior-local-barriers.md) by identifying a concrete parity pattern for which additional visible flags cannot be suppressed. The prime sign read below is an exact identity, not an independence assumption.

## Sharp one-row inequality

Suppose n consecutive absolute differences in a row are nonzero modulo M≥2. If their n+1 source values lie in an integer interval of width B≥1, the number of descending comparisons on this run is at least
```
c_(B,M)(n) = max(0, ceil((n−B)/(1+B_M))),
B_M = largest positive number ≤B not divisible by M.
```
Each of the n−k ascending comparisons increases by at least 1 and each of the k downward comparisons can decrease by at most B_M; the net increase is at most B. All decreases are visible flags modulo M by the hypothesis. The bound is sharp on arbitrary integer rows: start with 0,1,…,B and then repeatedly drop to B−B_M and climb back by unit steps. Truncate after n edges. In the parity case M=2 the denominator is 1+B if B is odd and B if B is even. The optimal example need not occur in an iterated prime array.

## A single interior parity source creates a fractal flag bill

Take D=2^r, r≥1. Suppose all seed parities are zero on [j−D+1,j+D−1] except a 1 at j, and that this full interval exists on the tape. At depth s∈[1,D−1] the affected cells [j−s,j] have exactly the Pascal row s modulo two; all their dependencies are inside the given interval. This uses that absolute differencing reduces to XOR. If the number of trailing ones in the binary expansion of s is k, its odd cells are runs of length 2^k, and there are 2^(popcount(s)−k) such runs. Indeed the first k digit positions are free in the submask test, the next is forbidden, and the higher positions label the disjoint runs.

Use B as a bound on the width of values in each parent row segment (a seed height bound suffices), and abbreviate c(n)=c_(B,2)(n). The flags live on distinct named edges across runs and rows. Summing the sharp one-row lower bound over all the Pascal runs gives
```
number of visible flags through time D−2
  >= c(2^r) + sum_(k=0)^(r−1) 3^(r−k−1) c(2^k).
```
For each k<r the higher free bits sum their 2^popcount weights to a power of 3; s=0 contributes zero and is omitted. The row with all r trailing ones gives the first term. In particular removing *all* those flags requires B≥D, already from the final full run. For fixed B the lower bound grows on the order of 3^r (counting only inside the cone). The number of odd cells there is 3^r−1, so that exponent cannot be raised. This proves an unbounded height cost for a full isolated **parity seed pulse** with no early visible flags, not for every construction of a lone flagged comparison with many interfering seed pulses. Endpoint truncation also invalidates the full-run argument and explains why the cheap endpoint construction can survive.

## Exact prime-residue projection and one saturated real run

Write the half-prime-gap seed as (p_(i+1)−p_i)/2 on odd primes. For any P=2^r, reduction modulo 2 of depth P−1 is the sum of the P consecutive half-gaps, because all coefficients in the Pascal row P−1 are odd. Thus the cell at i is odd exactly when p_i and p_(i+P) are in **opposite residue classes modulo 4**. A run of such mismatches between the two named residue strings forces visible flags in the previous row by the one-row inequality. No model for the distribution of those mismatches is assumed.

An exact sieve on the odd primes through 4,000,000 found the following longest runs in the indicated slabs. Width is the max minus min of the parent segment.

| depth | run length | parent width | forced flags | observed flags |
|---|---:|---:|---:|---:|
| 3 | 17 | 7 | 2 | 9 |
| 7 | 18 | 3 | 4 | 8 |
| 15 | 17 | 1 | 8 | 9 |
| 31 | 16 | 1 | 8 | 8 |
| 63 | 21 | 1 | 10 | 11 |
| 127 | 30 | 1 | 15 | 15 |

The depth-127 run starts at the column of prime 640139 and its last seed dependency is 642281; its parent alternates 0 and 1, and all 15 predicted descents occur. Replay: make all consecutive half-gaps from the sieve, repeatedly difference, find the longest contiguous run of odd entries at each marked depth (first on a tie), then take the n+1 corresponding values from the preceding row. These are finite data and do not provide the actual-prime long-run or Cramér bounds sought in the [deterministic analysis](https://arxiv.org/abs/2607.08712). They do show that a narrow preceding row can make the flags compulsory, not rare.
