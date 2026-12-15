# Two adjacent-first batches have a sharp square-root overhead on even dyadic levels

In the [dyadic prime-sign comparison model](https://github.com/eliottcassidy2000/math/blob/478be183e23fe25c95d5163b96404dd23cb72974/research/ramanujan_gilbreath_dyadic_comparison_adaptive_one_lie_exact.md), each query is a nonwrapping comparison of indices at power-of-two distance, and all sign tapes up to complement are allowed. The physical query is a cell of the corresponding Lucas row. One response may be wrong. Full adaptivity costs N+log₂N at N=2^m, and fixed banks cost 3N/2 for m≥3. There is an intermediate two-batch answer: if the first batch includes the adjacent path, the optimal overhead is Θ(√N), with leading constant exactly 1 along even m. This does not lower-bound first batches omitting part of the adjacent path.

For N=2^m≥16 let B(N) be the best worst-case number in this adjacent-first class. Then
```
N−2+√(N−1) ≤ B(N) ≤ N+1+min_r [r+N/(4r)],
```
where r ranges over powers of two with 2≤r≤N/4. Thus the upper bound is N+√N+1 when m is even, and N+(3/√8)√N+1 when m is odd.

## First batch: stagger the half-block audits

Write L=N/2 and b=L/r, so b≥2 and b/2 is a dyadic length. In addition to all N−1 adjacent edges, query the r+1 length-L intervals whose starts are
```
0, b, 2b, …, (r−1)b, L−1.
```
All are nonwrapping. XOR each interval's reported adjacent edges and compare with the corresponding audit to obtain an r+1-bit syndrome. Every edge is covered. Syndrome zero means no lie. If it is nonzero, the lie is spent and is either an adjacent edge with that interval-membership signature, or the audit itself when the syndrome is its unit vector.

As the adjacent edge moves left to right, the nonempty signatures are distinct prefixes of the audit list, then the full set for the central edge, then distinct suffixes. Every signature appears in a contiguous run of at most b edges. There can also be one audit-error candidate (a dummy, absent from all path-edge intervals).

## Second batch: distinguish an entire run with staggered short windows

Embed the candidate run in any containing length-b interval, possible since b≤N−1. Put q=b/2. Query the q length-q windows starting at offsets 0,1,…,q−1 of this containing interval, plus its last adjacent edge. Compare each result to the corresponding XOR of the *original* adjacent replies. Because the lie has been spent, the residual pattern gives the membership of the erroneous adjacent edge in those windows, or the all-zero pattern if it was an audit error. The first b−1 candidate positions give distinct nonzero prefix/suffix patterns; the last position is distinguished by its own read. Hence all b positions and the dummy have different signatures. This is one fixed reply-dependent batch of q+1 reads. Repeating an earlier comparison is allowed under the stated model. In total the cost is N+r+b/2+1.

## Lower bound for any adjacent-first design

Let the first batch consist of all N−1 adjacent edges and r extra comparisons (possibly repeats). On the N−1 ordered edge positions, each audit contributes an interval indicator. The entire membership signature is constant on at most 2r+1 runs, even if some edges are uncovered. Thus some signature belongs to at least ceil((N−1)/(2r+1)) adjacent positions. Fix one first transcript with that syndrome and arbitrary adjacent replies. For each position with that signature, correcting just its adjacent reply gives a different feasible actual tape with exactly one wrong answer on the common first transcript.

After that transcript the second batch is fixed. On the ordered candidate positions its answer vector is a fixed baseline plus an interval indicator for each comparison. Each query makes at most two transitions when moving between candidates in order, because restriction to a subsequence preserves an interval. With s second-batch reads there are at most 2s+1 distinct candidates it can separate. In particular
```
s ≥ ( (N−1)/(2r+1) −1 )/2.
```
Add the adjacent path and r audits and use r+(N−1)/(4r+2)≥√(N−1)−1/2. This yields the lower bound, even if arbitrary non-dyadic nonwrapping comparison lengths were permitted. The order of the candidate addresses, not just their count, is responsible for the gap from unrestricted feedback.

This is reconstruction in a parity-only, one-wrong-read model, not a theorem forcing a mismatch or a bound on prime gaps or the integer carry. The middle syndrome is a concrete instance of the [marked mixing path reservation](https://github.com/eliottcassidy2000/math/blob/1c348dfdcc733bd3a9d0616dffcb0adb2ed494ed/research/weil-bott-complete-mixing-graph-adaptive-one-error-exact-odd.md); in that carrier the read gives an edge bit and here it gives an endpoint comparison, so their exact budgets are not identified. Compare also the [fixed all-error dyadic comparison benchmark](https://github.com/eliottcassidy2000/math/blob/7adc35d77b7fd877f25a28815a63934ccee39cdc/research/gilbreath-dyadic-comparison-exact-all-noise.md).
