# Sharp score spacing under a short shared Pascal bank

[Single-score optimization](https://github.com/eliottcassidy2000/math/blob/003e29fd8a9bde2feb44660bd4019386f94cb02f/research/euclid-gilbreath-weighted-short-pascal-bank-linear-scan.md) finds the smallest and largest weighted scores on a common binary phase. Those endpoints need not tell whether a quota window contains a legal phase. The following sharp bound says how much width suffices.

Let P=2^k, let 1<=t<=P, and let C_t be the span over F_2 of the Pascal columns 0 through t-1 evaluated at addresses 0,...,P-1. Write S(f)=sum_x w_x f(x) for f in C_t, with arbitrary real signed weights |w_x|<=W. An affine shift of the code can be absorbed into the signs and an additive constant. Consecutive distinct attainable scores differ by at most

    W P / 2^floor(log2 t).

This is sharp for every P,t. In particular on 64 residues the maximum gap is 2W for **every** t from 32 to 63, even though the unique minimizer from the full 64-column bank can first appear at 61 or 64. Minimum loss relative to another bank and spacing within this bank are different quantities.

## Proof

Let q be the least power of two at least t. Since every permitted mask ignores the address bits above q, compress each residue mod q into its signed total. The new absolute weights are at most V=(P/q)W.

* If q=t, all flips on q residues are free. Starting at the minimum, flip the coordinates one at a time to reach the maximum. This gives a monotone ladder with steps at most V, hence no larger gap in the full score set.
* If q>t then t>q/2 and every function ignoring the highest remaining address bit is available. Take a minimizing flip f_*. For any opposing pair (x,x+q/2), both bits may be flipped together with no change to the other pairs. Their difference in the signed score has absolute value at most 2V. At a minimizer none of the pair flips lowers the score. Flipping every pair, once each, gives a monotone ladder from f_* to its complement, a global maximizer because the constant Pascal column belongs to the bank. Additional phases can only shorten its largest gap. Here 2V equals the stated bound.

For sharpness use all weights W>0. If q=t, the scores are the multiples of (P/q)W, and the unit-on-one-residue function attains the first positive value. If q>t, every available monomial has even weight on q addresses: the only odd-weight monomial is the full k'-bit product where q=2^k', which is column q-1 and is missing. The flip of one opposing pair is available, and all scores are multiples of 2(P/q)W. Thus the first positive value attains the bound. The proof also gives per-instance bounds by replacing V with the largest compressed magnitude in the free case, and by taking the largest pair-flip increment at f_* in the truncated case.

## Two opposed renewal quotas

If the same binary phase acts on two blocks with opposite fiber biases, the variable part of their combined live count vanishes. Write the constant total as T; a demand of at least u and v live hits on the two blocks is exactly a requirement that the first score be in [u,T-v]. After clipping that interval to the achievable extrema, width at least the gap bound suffices. For integer scores and bound G in positive integers, a clipped integer interval of width G-1 suffices (it contains G consecutive integers); neither criterion says that independent block minima are simultaneous. The interval guarantee applies as stated only to complementary counts or opposite aggregated fiber biases, not to arbitrary collections of checkpoints.

This complements the [few-relation weighted certificate](https://github.com/eliottcassidy2000/math/blob/664985427c76e91f0aeba598f193a260baa3e300/research/cauchy-gilbreath-fragment-credit-few-relations.md): scalar extrema require one optimization; the pair-flip ladder explains when a quota interval between extrema cannot be missed. Checked all bank flips for 2,800 signed instances over P=2,4,8, every bank length, and the unit-weight sharp witnesses at those sizes. This is an exact binary-phase statement after certification, not a bound on unscaled prime gaps or root-wall renewal.
