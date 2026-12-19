# Under center alternation, every left column has logarithmically many near-period mismatches

The [Rule 90 and Rule 150 controls](https://github.com/eliottcassidy2000/abstract-structures/blob/2f5eecc7f0d251c495c4217f80186c53010ad89d/abstract-concepts/rule90-rule150-fixed-column-exact-shift-law.md) distinguish logarithmically sparse shift mismatches from positive mismatch density. The public singleton of Rule 30 has a conditional **logarithmic lower bound** at each fixed left column and at site +1. This is stronger than aperiodicity but not a positive-density claim or an exclusion of center alternation.

Suppose the center alternates starting with zero at physical tick T₀. At a fixed left depth d≥1, let y be the picked phase of its [triangular right-mark readout](https://github.com/eliottcassidy2000/math/blob/93966dc227eca3efbd5d563290cba668d605d8a5/research/rule30-alternating-center-all-left-columns-triangular-readback.md), and set k=floor(d/2). Thus y_j=s_(j+k) XOR a function of s_j,…,s_(j+k−1), where s is the sampled right neighbor. At site +1 use y=s and k=0. For an arbitrary fixed positive sample lag p put
```
C=2^(k+1) p,    A=ceil((T₀+1)/2),    D=2C+A.
```
**Every interval of sample indices [n,2n+D] contains some j with y_j ≠ y_(j+p).** In particular there are at least log₂ N−O_(d,p,T₀)(1) such discrepancies among the first N samples.

## Synchronized tapes and two possible completions

A finite s-window of length m has **at most two** completions to a full right-neighbor window of 2m physical ticks, under the alternating center. The intervening bits through the last mark are all forced by the [two-site decoder](https://github.com/eliottcassidy2000/math/blob/ac0dd6c6e31fa8c0f62af7a2e998e8af93693d43/research/rule30-alternating-center-all-periodic-gap-tails-excluded.md). After that mark, the remaining zero states toggle, allowing at most two choices of initial state. The same two-choice bound holds if there is no mark. This argument needs no upper bound on the gaps.

Now suppose y agrees with its p-shift throughout [n,2n+D]. Take the 2^(k+1)+1 equally spaced starts n,n+p,…,n+C, and look at their length-k initial s-states. Three starts have the same k-state. Because their y-windows agree in phase and length, the triangular forward reconstruction gives identical s-windows of length m=n+C+A at these three starts. Indeed all needed y indices lie no later than n+C+m−1=2n+D−1. With only two full completions, some two of the three full right-neighbor windows agree, including their intervening bits. The center windows agree as well.

The later physical start is T≤T₀+2(n+C). The matching interval contains offsets 0,…,2m−1, and 2m−1≥T by the choice of A. The inverse local rule transports equality T sites left, comparing the earlier vacuum to the later live edge at site −T. This is impossible. All comparisons use the public singleton's expanding left edge, not a center-period argument on unrestricted strips.

Apply the interval claim to disjoint intervals recursively beginning at n_(r+1)=2n_r+D+1. Their endpoints grow geometrically with ratio two, and each contains a distinct mismatch, yielding the logarithmic bound.

## Physical time shifts

In the complete column, physical shift 2p includes the selected sample comparisons and hence has at least log₂ N−O(1) mismatches through physical tick N. For any odd shift r, a discrepancy at shift 2r requires a discrepancy at r at either of its two steps. Thus M(N,2r)≤M(N,r)+M(N+r,r)≤2M(N,r)+r, giving at least (1/2)log₂ N−O(1) at odd shifts. These are lower bounds only. They do not imply a positive mismatch density, even under the alternation hypothesis.
