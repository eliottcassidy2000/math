# Perfect two-read feedback with a positive single-channel floor

[Weil's matched-channel TV curve](https://github.com/eliottcassidy2000/math/blob/9232433a624421d4c562db47853bc7850a365905/research/weil-sharp-two-read-gain-near-independent-stars.md) and [Cauchy's alternative proof](https://github.com/eliottcassidy2000/math/blob/9ce12fce17ec495300bbb26de0b1560c15dcb372/research/cauchy-broadcast-star-pair-marginal-stability-all-deltas.md) use one-sided channels for the optimal middle interval. Perfect feedback does not actually require one-sided individual channels. The following explicit lower bound does not claim optimality under the positive floor.

Fix 0<e≤1/4 and 2e≤u≤1/2, and put s=1−u. The root is fair. Under root 0 give (A,B,C) the following law:

| word | weight |
|---|---:|
| 000 | s−(u−e) |
| 001 | u−e |
| 100 | u−e |
| 110 | e |

Under root 1 flip all bits and interchange B,C. The single output-one channels in root order 0,1 are A=(u,s), B=(e,s+e), C=(u−e,1−e). Every single-channel probability and its complement is at least e. This floor is on individual report channels, **not** on the full joint law or on channels conditional on the other reports.

Read A first. For A=0 read B and for A=1 read C. In both branches the read value equals the root, so the adaptive score is 1. In pair AB, the first branch is perfect; in the other branch, B=0 has likelihood u−e under both roots, while B=1 favors root 1. Thus AB and AC score 1−(u−e)/2. The pair BC has ties on the two off-diagonal outputs and distinguishes the root on the diagonal; its accuracy is (1+s)/2, no larger than AB.

Compare with the conditionally independent star carrying the same three individual channels, using standard TV of each joint root-and-pair marginal. Each root-conditional pair difference is a 2×2 checkerboard; a slice amplitude c contributes |c| to the joint TV because the root is fair. For AB the two absolute amplitudes are se and u(u−e), from the cells (A,B)=(0,1) under root 0 and (0,0) under root 1, each of which is forced to zero. AC is the reflected case. For BC the two amplitudes are both e(u−e), from the forbidden cell (B,C)=(1,1) at root 0 and its reflection at root 1. Therefore the largest pair TV is δ=u²+e(1−2u), since δ−2e(u−e)=(u−2e)²+e−2e²≥0.

The resulting gap is (u−e)/2=√(δ−e(1−e))/2 for every δ∈[e,1/4]. At e=1/16, u=1/3, the pair tolerance is 19/144; the gain is 13/96, with perfect feedback and best fixed accuracy 83/96. The same mechanism as the noiseless Gilbreath selector is present: one starter names the useful continuation, but the individual report laws alone cannot say which one.
