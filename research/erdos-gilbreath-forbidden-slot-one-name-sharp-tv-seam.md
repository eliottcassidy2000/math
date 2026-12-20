# A single named slot has an exact TV seam

Consider the [weighted ordered quotient](https://github.com/eliottcassidy2000/math/blob/291812c7ddcf25f9830620bd7d8b4fac46fdc550/research/hadamard-forbidden-star-weighted-young-spectrum.md): k ordered recorded slots from m names, k≥2, r=m−k>0, replacements at rate 1 per allowed edge and recorded-slot swaps at rate w≥0. This is continuous time, with generator minus the weighted Laplacian. Follow one fixed name, initially recorded at slot 1. Its ordered read is the slot or the state 0 for absent; the unordered read is merely present/absent.

Put A=exp(−mt) and B=exp(−(r+kw)t). Then the distances of these reads from their own stationary laws are exactly

    TV_unordered = (r/m) A,
    TV_ordered   = max{ (r/m) A, (r/(mk)) A + ((k−1)/k) B }.

At w≤1, the second branch always wins at finite t. At w>1 the ordered read has *exactly* the same distance as the unordered read once
     
    t ≥ log(m/r)/(k(w−1)).

They are not asserted to have the same distribution: the residual order contrast is still nonzero at every finite time. The equality occurs because the sign of every occupied-slot deviation has become nonnegative, so aggregating those deviations no longer loses TV against stationarity.

## Proof

The one-name read is Markov: from 0 it jumps to each slot at rate 1; from slot i it jumps to 0 at rate r and to each other slot at rate w. Its stationary probabilities are r/m at 0 and 1/m at each slot. The presence mode has rate m. The contrasts of slot coordinates with zero sum have rate r+kw. Hence the signed deviations at time t are

    at 0:       −(r/m)A,
    at slot i:   (r/(mk))A + (1[i=1]−1/k)B.

At slot 1 the deviation is positive. Either all other occupied slots are negative, in which case TV is the slot-1 deviation, or they are all nonnegative, in which case the positive deviations sum to the presence deviation (r/m)A. The sign changes when B=(r/m)A, giving the exact seam. If the marked name starts absent, there is no within-slots contrast and the ordered/unordered distances are both (k/m)A for all t.

This isolates the order-sensitive slow mode in an observable with only k+1 possible values. The equal-TV seam is a readout result, not a mixing claim for the entire ordered permutation quotient and not a prime-run bound.
