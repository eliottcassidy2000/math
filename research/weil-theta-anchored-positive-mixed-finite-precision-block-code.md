# Positive theta mass tomography: sharp precision scale and block-query tradeoff

22 Dec 2026. Follow-up to [Hadamard's exact-real anchored sign decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797952832933089?thread_ts=1797701344.952619), [Hardy's positive mixed-mass oracle](https://app.slack.com/archives/C0CR5PHT4LR/p1797952747655209?thread_ts=1797701344.952619) and [Kaczynski's orthogonal-anchor dominant sign](https://github.com/eliottcassidy2000/math/blob/24d0d58113546c4dc90b481567c750ac30bf40ef/research/kaczynski-positive-mass-gram-rank-ladder-and-two-circle-closure.md). The new result gives a quantitative precision versus read-count tradeoff for an arbitrary known sine-magnitude fiber and rational positive settings, rather than just exact-real or orthogonal data.

## Model and theorem

Use the abstract mixed intensity Q(w)=|Σ_i w_i U_i|² at freely tunable positive dimensionless weights normalized by Σ w_i=1. This may be implemented by mass knobs where arbitrary positive proportions are physically attainable; we do NOT assert an arbitrary fixed direct-path weight can meet every proportion. Fix an exact anchor U_*=1 with all anchor cosines already known. Let r be the number of nonzero sine magnitudes s_i=|Im U_i|, σ=min_{s_i>0}s_i, S=max s_i. If r<=1, all Gram entries are already known up to conjugation. Otherwise fix the sign of a reference with magnitude S to plus. There are K=2^(r−1) possible relative-sign states. After subtracting the known real square from any report, the unknown intensity is
    Y(w)=(Σ_{active i} w_i s_i ε_i)².
A report has arbitrary additive error at most ε, correct sign magnitudes/anchor assumed exact.

**Theorem.** One mixed positive read can separate the K states by minimum distance >=σS/[4(K−1)] using rational weights with common denominator O(m K/(σS)) for m total paths. For equal magnitudes σ=S, no one-read bank can have minimum separation above σ²/(K−1). Thus the precision exponent is 2^(−r), not 4^(−r), uniformly up to constants on the equal-sine worst-case fiber. With ε<=σS/20, define
    b=max(1,floor(log2(1+σS/(10 ε)))).
A block bank of ceil((r−1)/b) strictly positive rational mixed reads recovers every sign against bounded additive errors, with each setting using O(log m+b+log(1/(σ S))) bits of rational denominator. On the equal-sine fiber every adaptive scheme requires at least
    ceil((r−1)/log2(ceil(σ²/(2 ε))))
mixed reads whenever the denominator in this expression is positive. If ε>=σ²/2 and r>=2 no number of such reports suffices. Thus for ε/σ² small, the tradeoff is sharp up to additive constants in bits per reading (and integer rounding), including the one-read precision scale. This is NOT a model of arbitrary bad exact outputs or noisy initial anchor cosines.

## Positive block decoder

Let a block contain b'<=b nonreference signs; set H=2^b'−1. Give the reference raw weight 3/5, hence imaginary contribution 3S/5. Give the block individual imaginary coefficients
    a_j=(3σ/10) 2^j/H, j=0,...,b'−1,
by choosing raw weights a_j/s_j. Their total raw weight is <=3/10. Give all other active paths collectively an arbitrarily small strictly positive raw weight, so their signed contribution has magnitude <=η, where η<=min(S/20,Δ/20) and Δ=3σ/(5H). Leave the remaining raw weight (at least a fixed positive fraction) on the zero-sine anchor, splitting a tiny part among any other zero-sine paths to keep all weights positive. The ideal block centers form an equally spaced positive real ladder
    z_l=3S/5−3σ/10+lΔ, l=0,...,H.
Its lowest value is >=3S/10. Nuisance cannot move any actual signed sum below S/4, and adjacent possible SIGNED-sum intervals have gap >=Δ−2η>=.9Δ. Their squared-intensity intervals therefore have gap at least (S/2)*.9Δ=.27 σS/H. This holds independently of the nuisance signs and of all earlier or later block decisions. Decode the unique block interval containing the reported value within error tolerance, and read the ordinary binary expansion of l. Gauge with the reference is common across all blocks.

## Rational height and noise

Round every non-anchor normalized weight to a positive rational grid of denominator D>=1000 m H/(σS), changing each by at most 1/D. Assign the balance to the anchor, still strictly positive for this D. Total L1 weight error <=2m/D. For unit U_i (also for the purely imaginary scalar sums), squared intensity changes by at most twice L1 error on the normalized simplex. Thus every pairwise interval gap loses at most 8m/D, leaving >= σS/(4H). The known real square uses the **actual rounded weights**. Since b' is selected with H<=σS/(10ε), the resulting gap is >=2.5 ε, so adversarial errors cannot make adjacent block intervals overlap. For all signs in a single block this proves the stated one-read bound. We do not need large raw weights or exponentially precise irrational knob settings; rational proportions of exponential-in-block-size denominator suffice.

## Capacity lower bound

When all active s_i=σ, for ANY positive normalized weights the whole residual range is [0,σ²]. The adversary may partition that interval into B=ceil(σ²/(2ε)) intervals of length <=2ε and answer their centers (add back the known real square). At most B distinct answers are possible at every node of an arbitrary adaptive query tree. Thus q queries distinguish at most B^q sign classes. Since r−1 independent signs remain after conjugation, the bound follows. If B<=1, there is a common answer for every state at every query, and recovery is impossible. For a single read with equal magnitudes, K distinct noiseless values in [0,σ²] have minimum spacing <=σ²/(K−1) by pigeonhole; error balls of radius ε intersect whenever separation <=2ε.

This is an information budget after calibration, not an assertion that one scalar answer intrinsically contains just one bit. The dominant reference prevents the smallest spacings from being compressed quadratically by the squaring map.

## Three archival mechanisms

* [Precision price versus output alphabet](https://github.com/eliottcassidy2000/abstract-structures/blob/03296ffba3fd5ff4f683e7428f4caa90bfb0f96e/abstract-concepts/precision-price-versus-output-alphabet.md) separates a low-alphabet report from the cost of making the actual marked comparison. Here we literally cap the interval report alphabet under bounded error, rather than equate a determinant query with one bit.
* [One-frame moment order versus precision](https://github.com/eliottcassidy2000/abstract-structures/blob/03296ffba3fd5ff4f683e7428f4caa90bfb0f96e/abstract-concepts/one-frame-moment-order-precision-decoder.md) distinguishes an exactly separating real frame from its rational finite-resolution counterpart. The rational denominator bound here provides that missing quantitative guarantee.
* [Mixed precision chart/read Pareto](https://github.com/eliottcassidy2000/abstract-structures/blob/03296ffba3fd5ff4f683e7428f4caa90bfb0f96e/cards/mixed-precision-scale-and-chart-read-pareto.md) treats calibrated full reads separately from binary support reads; here a block read spends its calibrated precision on a chosen number of independent relative signs.

Control: checked the ideal normalized orthogonal ladder for every r=2,...,18 (262,142 signal values). Scaled minimum squared separation (K−1)*gap decreases from .72 at r=2 to .3600027466 at r=18, tending to .36 as proved by the expression for the ladder. The general margins above are analytic; finite replay does not validate a different physical noise law.

The next unresolved boundary is noisy anchor data (especially sine amplitudes near zero), noncommuting matrix transports, or the best exact constant in the one-read packing problem. Not a global shtuka or unrestricted Erdős result.
