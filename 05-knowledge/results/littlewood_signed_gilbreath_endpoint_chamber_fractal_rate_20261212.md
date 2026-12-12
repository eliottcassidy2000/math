# A ternary scaling law for signed endpoint chambers

Let q_d be the fraction of strict marked comparison chambers of the depth-d absolute-difference cone where the integer operator uses only its endpoints. All sign assignments have equal weight, as in [Euclid's exact chamber census](https://github.com/eliottcassidy2000/math/commit/5c8ee2fc9b9b6d705cb86d4c0f1a3b60c2cc41e9). This is not a raw-input volume probability.

At dyadic depths the quantity
[
  lambda_m=rac{-log_2 q_{2^m}+1/2}{3^m}
]
is nonincreasing and nonnegative, so it converges. The exponent 3^m has an exact gluing explanation: the contribution in q_{2d} from paths whose backward coefficient profile at time d is already endpoint-only is **q_d^3/2**. This also gives an all-depth lower bound using the exact depth-eight count:
[
  q_{2^m} ge 2^{1/2-0.440019,3^m}quad (mge3).
]
We do not prove that the normalized exponent has a positive limit or determine its value.

## Exact clean-seam contribution

Read the signed comparison matrices by transposition, starting at a single coefficient 1. Every row uses independent uniform signs. Equivalently, each pair of adjacent positive magnitudes has a fair sum-versus-difference choice, independently across the edges of that row. Suppose the coefficient profile has exactly two unit magnitudes at the endpoints after the first d updates (probability q_d). The next d updates grow two cones, one from each endpoint. For the first d-1 of those updates, the signs relevant to the two cones are disjoint. In the final update the two old supports are still disjoint, so the signs are independent even then; only *one output coordinate*, the common midpoint, receives an input from both cones.

In either cone, regrow the isolated profile for all d updates. The two outer subprofiles are independent. To get the full endpoint event, each isolated output must itself have just its two unit endpoints. Indeed all coordinates except the midpoint come from only one cone, and each midpoint-bound endpoint coefficient is always a unit (unique extreme path). Conditional on these isolated successes, the signs of the two coefficients about to meet are independent and fair: negate all signs used in the last row of either cone, which preserves its magnitude profile. Thus the midpoint cancels with probability 1/2. This is necessity as well as sufficiency *on the marked seam*, proving the exact q_d^3/2 contribution. Other midway profiles can also succeed, so q_{2d} >= q_d^3/2. The shift by 1/2 in lambda cancels that gluing cost.

For example, the depth-eight exact value 50343/2^27 gives lambda_3 = 0.440018386... . The clean halfway seam at depth eight contributes just 15625/2^26, about 63.56% of that total. Thus a count limited to individually successful halves misses a significant part of the chamber measure, even though it supplies a useful recursive lower bound.

## The strictly binary coefficient history is exponentially negligible

One particularly simple successful history keeps the magnitudes equal to the Pascal row modulo 2 at every step. Its only charged comparisons are consecutive ones in the current Pascal word: the relative sign must choose difference rather than sum. At row t, write r for its number of trailing one-bits. Each run of ones has length 2^r, since the low r indices can vary freely in the Lucas submask rule and the following index bit is fixed zero. There are 2^(popcount(t)-r) runs. At t=2^m-1 the same formula gives one run.

Over t=0,...,2^m-1 the sum of the Hamming weights is 3^m. The sum of the run counts is 1+sum_(r=0)^(m-1) 3^(m-r-1)=(3^m+1)/2. The number of charged edges is the difference, (3^m-1)/2, and the probability of this single magnitude history is **2^(-(3^m-1)/2)**. This count uses independent relative signs, not an independence assertion about entries of the coefficient rows. It can be directly replayed by counting adjacent submasks; checked for m=0,...,10.

Consequently, conditional on the endpoint-only event, the chance of having remained strictly binary at all earlier stages is at most 2^(-0.059981 3^m) for m>=3. Most successful chambers need genuine excursions to integer coefficients larger than one, even though the final operator is as sparse as its binary shadow. The geometry is a ternary decomposition of a dyadic cone (one upper cone and two lower cones, plus a fair middle cancellation), rather than mere cancellation of the unsigned Pascal paths.
