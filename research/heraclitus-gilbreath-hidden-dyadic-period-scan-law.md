# Detecting a hidden aligned period despite near-full local fairness

The [intrinsic de Bruijn guard](https://github.com/eliottcassidy2000/math/blob/a56aa0894ed3d3d59da22507d14e1189614efb77/research/gilbreath-two-term-local-normality-intrinsic-debruijn-guard.md) can keep all its specified short-window word tests relatively fair while carrying an exact dyadic period at the marked endpoint. Here is a short, deliberately nonlocal test for that period, its exact false-positive law, and a sharp information threshold in a hidden-copy model. These are synthetic and fair-bit comparisons, not estimates for consecutive primes.

## A common reference does not force dependence in this particular scan

Take r newest raw gap parities as word R. For H candidate dyadic lags, select an r-bit word W_j at each lag, with all H+1 windows disjoint. This is automatic when the smallest lag is at least r. In one independent fair tape, conditional on R, the H distances d_H(R,W_j) are independent Bin(r,1/2), with a conditional law that does not depend on R. Thus even unconditionally the distances are independent. The probability that some candidate is within e flips is exactly

    1 − (1 − p_(r,e))^H,       p_(r,e) = 2^(−r) sum_(i=0)^e binom(r,i).

If e is fixed and H grows, the threshold is r=log₂ H+e log₂ log₂ H+O(1): below it by a diverging amount there is a false match with probability tending to one; above it by a diverging amount there is none with probability tending to one. More generally the number of hits is Bin(H,p_(r,e)), with Poisson limit when H p_(r,e) tends to a positive finite constant.

On the synthetic tape, let A be the dyadic coding period of the latest plateau. Each candidate lag that is a multiple of A and stays inside the periodic suffix gives an exact match. The [zero-strip analysis](https://github.com/eliottcassidy2000/math/blob/266c296d641171bfb8200ea800094851e68b7e7b/research/gilbreath-local-normality-vanishing-cube-tests-before-pulse.md) verifies that suffix explicitly; the guard improvement leaves it intact. With at most e adversarial raw flips in the observed bits, a matching pair now has distance at most e. Against a fair tape with the same adversary, false acceptance is possible exactly when the originally smallest distance is at most 2e: one change alters at most one disagreement for a fixed pair, and a chosen pair can be brought to threshold by repairing that many disagreements. Use p_(r,2e) in the same exact scan formula.

The period exponent is between about L/2 and L+O(1), where L=log₂ log n, by the guard schedule. Thus a scan over H=O(L) dyadic lags contains the true period, fits well inside the available periodic suffix, and uses only r=O(log₂ L) bits per word for any fixed error budget. This is much smaller than the tested contiguous local word width, but the spacing of the selected copies matters. There is no assertion that these distances are binomial on primes.

## The sharp threshold is not merely a union-bound artifact

Consider this finite null/alternative experiment. Under Q the reference and all H candidates are independent uniform r-bit words. Under P choose an unknown index uniformly and make its candidate an exact copy of the reference, leaving every other word fair and independent. Let K count the exact matches, and write p=2^(−r), lambda=Hp. The pointwise likelihood ratio is K/lambda: for any fixed candidate, replacing it by the reference multiplies the null density by p^-1 on its match event and by zero otherwise. Hence K contains all available information for testing this particular alternative. Under Q it is Bin(H,p), and under P it is 1+Bin(H−1,p). In particular

    TV(P,Q) = (1/2) E_Q |K/lambda−1|.

If lambda tends to infinity this is at most 1/(2 sqrt(lambda)) by the binomial variance and Cauchy–Schwarz. If lambda tends to zero, the event K>0 has P-probability one and Q-probability tending to zero. When lambda tends to c>0 with H tending to infinity, the two count laws converge in total variation to Poisson(c) and 1+Poisson(c) (pointwise convergence and total mass one suffice). Their total variation is exactly the largest point mass of Poisson(c), since the differences between successive terms telescope on the increasing and decreasing sides of its unimodal mass function. This gives the full critical transition for r=log₂ H+O(1), not just the first union-bound threshold.

The alternative in the last paragraph has exactly one *planted* copy, which can coincide with other matches by chance. The periodic tape may give many deterministic copies. The lower bound is for the stated hidden-copy experiment, not a claim that every simpler periodic alternative is equally hard. This addresses the gap between contiguous local fairness and named-rank alignment without transferring a fair probability to prime gaps.
