# A Pascal mass bound for the eta-square Gilbreath decoder

This strengthens the [endpoint decoder](https://github.com/eliottcassidy2000/math/blob/23b8cbe635ed8cabdc7347ceb5e92bb0fe7efb52/research/gilbreath-eta-square-transform-integer-decoder.md) for any consecutive-prime block above 3, and in fact any increasing integer block if the transformed data are allowed in (1/24)Z. It does not control the leading wall at 2.

Let a window of t+1 increasing inputs lie in [P,P+R], keep H=2P+R>0, and write Q(x)=(x²−1)/24. Take the two largest weights w₁,w₂, **with multiplicity**, from row t−1 of Pascal's triangle; for t=1 take w₂=0. Then at its apex,

    |24 D^t Q − H D^t p| ≤ (w₁+w₂) R²/4.

The earlier sufficient uniform bound was 2^t R²/8; the new factor is smaller by order √t. If all the starting inputs share a residue mod d, future rows are multiples of d: scale and round **to that lattice**, not all integers. The sufficient inequality becomes H > (w₁+w₂)R²/(2d). Here d=2 is automatic for the odd primes, and d=6 applies to the 6/12-gap sector. Both use the same transformed row and endpoint mark.

## Proof

Write offsets c_i=p_i−P and first-row errors E_i=(c_(i+1)−c_i)(c_i+c_(i+1)−R). This expression is exact because Q is increasing on the positive input window. It is also the integral of 2x−R over the gap interval [c_i,c_(i+1)]. The gap intervals have disjoint interiors. Consequently the total of positive signed errors is at most the positive integral over [0,R], R²/4, and the absolute total of negative errors is at most the identical negative mass. Cancellation inside the one gap that may straddle R/2 can only improve both budgets.

On each subsequent row, the absolute error at a cell is at most the sum of the two absolute parent errors. Iterating gives Σ_i binom(t−1,i)|E_i|. The positive and negative supports of the E_i are disjoint. Their respective largest accessible weights therefore sum to at most w₁+w₂ (use zero weight for an empty sign support). This yields the claimed bound. The exact weighted first-row sum can also be used if the marked gap intervals themselves are available, but the universal decoder uses only the interval and the lattice mark. The argument bounds the error, not the number of distinct sign histories.

## Actual consecutive-prime check

[Fermat's twelve-prime witness](https://github.com/eliottcassidy2000/math/blob/2f00e0ebf9e96bdf427e16cc7711d2f34a981e7e/research/fermat-gilbreath-actual-twelve-four-exception-five-trillion.md) starts at P=3009013774379 with offsets (0,12,18,30,42,48,54,60,72,78,84,90). It has span R=90 and d=6. Row 11 uses w₁+w₂=252+210=462. The earlier integer-rounding test would require H>4,147,200; here the lattice and Pascal-mass test requires only H>311,850. The actual depth-11 original apex is 0 and the transformed apex is 12, so the curvature defect is still present (24·12=288). The marked decoder returns 0. The maximal exact errors in 24-scaled units across each full row are (936,576,504,864,936,1080,1440,1872,2160,2232,288), using the common endpoint scale. No new prime-length record follows.

## Archive transfers and novelty

* The [constant-phase tape card](https://github.com/eliottcassidy2000/abstract-structures/blob/731bba8193bed51c3a8523a8dc2d0bebb1853d9a/abstract-concepts/constant-phase-potential-for-branching-prime-tapes.md) separates residue/phase from the branching tape. Here the shared residue gives the exact coarser readout lattice, not a phase lock.
* The [three-offset interval dual](https://github.com/eliottcassidy2000/math/blob/f67dc5bfe5170483a5c4b437c53f335aa9c3e2ea/research/gilbreath-three-offset-actual-prime-switches-and-interval-dual.md) uses disjoint intervals so an obstruction cannot spend the same edge twice. The disjoint gap intervals here prevent reusing the same signed curvature mass at several first-row sites.
* The [older tournament cycle-product test](https://github.com/eliottcassidy2000/math/blob/c5595440d1a77b32e7809bb358c37696e27c1014/04-computation/tournament_zeta_function.py) distinguishes a pooled count from the incidence that certifies disjoint cycles. This warns against counting the same first-row error as an independent source on different Pascal paths. The transfer is a bookkeeping analogy, not a tournament proof of a prime statement.

Direct integer arithmetic checked the displayed twelve-prime rows and the bound in 181,987 additional finite cones. The all-depth bound above is analytical, but extending its marked interval to the actual prime-2 leading wall is not justified.

## Parallel proofs and a translation-stability check

[Heraclitus independently proved the two-binomial-weight bound and the even decoder](https://github.com/eliottcassidy2000/math/blob/d3d9b340392cf9c7fdc7d5b268daee6952ccfed5/research/heraclitus_gilbreath_eta_binomial_curvature_and_even_decoder.md) in parallel. [Littlewood's gap-weighted form](https://github.com/eliottcassidy2000/math/blob/6fa96248ead3feef9f92cee372addacb9d86b482/research/littlewood-gilbreath-eta-gap-weighted-decoder.md) controls the weighted sum from the maximum gap. The separate additions here are the exact mod-6 lattice accounting and a direct translation check for the actual witness shape.

For that shape the 24-scaled depth-11 curvature defect is exactly 288 for **every integer start P≥141**, not just the large prime placement. To check, store each positive-depth entry as 2P·A+B. Start with pairs (c,c²) (the common P²−1 cancels), subtract adjacent pairs, and negate a pair if its first nonzero coordinate is negative. Every sign used by this lexicographic calculation is valid once P≥max_{A>0} ceil(−B/(2A)). Here that maximum is 141, from the second cell in row 10, 2P·6−1692. The final pair is (0,288); at P=140 direct absolute differences give 264, so 141 is the sharp eventual threshold among integer translates. On translates where all transformed samples are integral the eta apex is 12; most translates do not consist of consecutive primes. This is stability of one verified shape, not a claim of prime occurrence.
