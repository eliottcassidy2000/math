# Sharp perfect two-read feedback with a positive single-channel floor

[Weil's matched-channel TV curve](https://github.com/eliottcassidy2000/math/blob/9232433a624421d4c562db47853bc7850a365905/research/weil-sharp-two-read-gain-near-independent-stars.md) and [Cauchy's alternative proof](https://github.com/eliottcassidy2000/math/blob/9ce12fce17ec495300bbb26de0b1560c15dcb372/research/cauchy-broadcast-star-pair-marginal-stability-all-deltas.md) use one-sided channels for the optimal middle interval. Perfect feedback does not actually require one-sided individual channels. The following curve is sharp among perfect policies on the specified radius interval; imperfect policies are not covered.

Fix 0<e≤1/4 and 2e≤u≤1/2, and put s=1−u. The root is fair. Under root 0 give (A,B,C) the following law:

| word | weight |
|---|---:|
| 000 | s−(u−e) |
| 001 | u−e |
| 100 | u−e |
| 110 | e |

Under root 1 flip all bits and interchange B,C. The single output-one channels in root order 0,1 are A=(u,s), B=(e,s+e), C=(u−e,1−e). Every single-channel probability and its complement is at least e. This floor is on individual report channels, **not** on the full joint law or on channels conditional on the other reports.

Read A first. For A=0 read B and for A=1 read C. In both branches the read value equals the root, so the adaptive score is 1. In pair AB, the first branch is perfect; in the other branch, B=0 has likelihood u−e under both roots, while B=1 favors root 1. The error on that second branch consists of half the tied likelihood u−e plus half the minority likelihood e at B=1. Thus AB and AC score 1−u/2. The pair BC has ties on the two off-diagonal outputs and distinguishes the root on the diagonal; its accuracy is (1+s)/2, also 1−u/2.

Compare with the conditionally independent star carrying the same three individual channels, using standard TV of each joint root-and-pair marginal. Each root-conditional pair difference is a 2×2 checkerboard; a slice amplitude c contributes |c| to the joint TV because the root is fair. For AB the two absolute amplitudes are se and u(u−e), from the cells (A,B)=(0,1) under root 0 and (0,0) under root 1, each of which is forced to zero. AC is the reflected case. For BC the two amplitudes are both e(u−e), from the forbidden cell (B,C)=(1,1) at root 0 and its reflection at root 1. Therefore the largest pair TV is δ=u²+e(1−2u), since δ−2e(u−e)=(u−2e)²+e−2e²≥0.

The resulting gap is u/2=(e+√(δ−e(1−e)))/2 for every δ∈[e,1/4]. At e=1/16, u=1/3, the pair tolerance is 19/144 and perfect feedback beats fixed accuracy 5/6. The same mechanism as the noiseless Gilbreath selector is present: one starter names the useful continuation, but the individual report laws alone cannot say which one.

## Upper bound for perfect policies

Adapt [Euler's perfect-feedback minority-mass proof](https://github.com/eliottcassidy2000/math/blob/3631b64ef83dae137317d679447b8f867955debc/research/euler-broadcast-perfect-feedback-star-tv-envelope.md). Let g be the gap of a perfect policy and fix a starter branch. Its root-conditional minority and majority masses are l and m. The other continuation used as a fixed pair yields l≥2g. The selected output that detects the minority root has stand-alone root-conditional probabilities a,b under the minority and majority roots. Perfection means the intersections on this branch are l and 0. The single-report fixed benchmark gives 1−a+b≥2g, and the floor gives b≥e. Hence the joint TV of this pair is

    l(1−a)+mb ≥ 2g l + e(m−l).

If the minority roots are opposite on the two branches, take l=L, the larger of their minority masses. The other minority mass is at most L, so m−l≥1−2L and δ≥e+2(g−e)L. For g≥e, use L≥2g to obtain δ≥4g²+e(1−4g). If a common minority root can be chosen instead, its two branch masses sum to one, so one l≥1/2 gives δ≥g≥4g²+e(1−4g) for e≤g≤1/4. The upper limit 1/4 follows by freezing the continuation on the more probable starter outcome and guessing on the other. For g<e the claimed envelope on δ≥e already holds trivially. Solving the quadratic yields the stated sharp value.
