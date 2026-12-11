# Rule 30 has a sharp histogram prediction horizon in the S268 tournament family

**Proved, 11 December 2026.** This is a prediction limit for block-count summaries on finite rings. It does not assert anything about the single-seed central column, arbitrary tournament Hamilton counts, or integer Collatz.

## Exact theorem

Let B_k(x) be the histogram of all N marked cyclic windows of length k in a binary ring x of size N, and let F be Rule 30: F(x)_i = x_(i−1) XOR (x_i OR x_(i+1)). For every t >= 1 and ell >= 1, put d = 2t+ell−1. For every N >= 2d+3, the least k such that B_k(x) determines B_ell(F^t x) for all x is exactly 2t+ell. Even inputs of weight two attain the lower bound.

For the [S268 four interacting tournament cells](session268_composable_tournaments_20261111/SYNTHESIS.md), the least initial histogram width predicting the time-t Hamiltonian-path count is exactly 2t+2 on N >= 4t+5. This sharpens S268's general upper bound and Rule 110 example to an all-horizon Rule 30 theorem.

## Proof

Each output ell-window is a deterministic function of the input (ell+2t)-window containing its entire dependency interval. Summing over starting positions proves the upper bound.

For the lower bound, take x with ones at {0,d}, y with ones at {0,d+1}. In both directions around the ring, the two cyclic inter-seed distances are at least d. Thus no input d-window includes both ones. For each of the d marked positions, exactly two windows have their only one there; the other N−2d windows are zero. The width-d histograms agree exactly. Any smaller histogram is a marginal.

On zero background the two endpoints of a single seed's time-s cone are always 1: in the exterior update one of the two extreme inputs is 1 and the rest are 0. Until two cones meet, the two-seed evolution agrees with the two disjoint isolated patterns.

* If ell = 1, d = 2t. The closer cones intersect in only the midpoint at step t. Its parents are (1,0,1), which Rule 30 sends to 0 instead of counting both isolated endpoints. All other sites agree with one or neither isolated cone, and there is no wraparound interaction. In the farther case d+1 the cones are disjoint even at t. The two final populations differ by exactly 2.
* If ell >= 2, both pairs of cones remain disjoint at step t. The closer right edge of the first cone and left edge of the second cone are 1s separated by exactly ell−1. In the farther case their separation is ell. The reverse gap around the ring exceeds ell−1 in both cases by the chosen N bound. Thus the number of forward pairs of ones at separation ell−1 is exactly one larger for x: internal pairs in the two translated isolated patterns contribute equally. This observable is a sum of entries of B_ell (select windows with both endpoints 1), so the histograms differ.

## Hamiltonian-count consequence

S268 uses distinct strong rigid cells in an ordered sum with H equal to the product of cell counts w_ab, where (w00,w01,w10,w11)=(215,179,245,201). With ell=2 the two outputs above have identical population and differ by one extra 11 pair for x. Cyclicity gives n01=n10, and at fixed population the change in the ordered (00,01,10,11) counts is (+1,−1,−1,+1). Hence H(F^t x)/H(F^t y)=215*201/(179*245)=8643/8771. The ratio holds for every horizon t and every allowed ring size, not just an isolated collision. More generally, this argument works for any nonzero pair weights with w00*w11 != w01*w10. If the cross-products agree, the pair-product readout instead depends only on population and the sharp width is 2t+1 when the two populations give different weights (positive weights and w00 != w11). For positive weights with w00=w11 and equal cross-products it is constant at fixed N.

The scope is sharp for contiguous histogram summaries, not all codes: an alternative nonlinear summary or a marked positional observation is not ruled out. The S268 ring carrier is not the two-wing folded cone tournament. They share the same local Rule 30 dynamics but use different graph observables.

## Exact replay

```python
from collections import Counter
def step(a):
    n = len(a)
    return [a[i-1] ^ (a[i] | a[(i+1)%n]) for i in range(n)]
def hist(a,k):
    n = len(a)
    return Counter(tuple(a[(i+j)%n] for j in range(k)) for i in range(n))
for t in range(1,25):
    for ell in range(1,13):
        d = 2*t+ell-1
        n = 2*d+3
        a = [int(i in (0,d)) for i in range(n)]
        b = [int(i in (0,d+1)) for i in range(n)]
        assert hist(a,d) == hist(b,d)
        for _ in range(t):
            a,b = step(a),step(b)
        assert hist(a,ell) != hist(b,ell)
        if ell == 1:
            assert sum(a) == sum(b)-2
        if ell == 2:
            assert sum(a) == sum(b)
            assert hist(a,2)[(1,1)] == hist(b,2)[(1,1)]+1
```

Next question: characterize finite-range scalar observables whose maximal-width coefficient cancels under Rule 30 iteration. The cross-product criterion gives the complete two-site answer for positive multiplicative weights.
