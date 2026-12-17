# Consecutive free-turn blocks share high rows across both selectors

Combine the [physical block-spread bound](https://github.com/eliottcassidy2000/math/blob/2d20a62cf80ec6ff74bdf0999b549af34dea90fd/research/gilbreath-prime2-free-turns-must-occupy-1311-depth-blocks.md) with the [paired pure and mixed rank budget](https://github.com/eliottcassidy2000/math/blob/608e0dbdce82abab0b753d504e0ffe49ff842224/research/gilbreath-prime2-both-selector-caps-joint-3933-to-7865.md). Local block counts can double-charge shared high rows at consecutive degrees. The following sharpened test tracks how many runs of occupied blocks occur at each high origin.

## Exact sets to count

Take the same P=8192, Q=2P, K=2048, and late free odd turns. Use the single ordinary Pascal atom for each such turn, with physical origin c and residual degree E=m−1−QK before choosing a selector. A negative E contributes nothing in either bank. In the pure bank the filtered corner reads a combination of the three Boolean coefficients at low positions u,u+1,u+2; the mixed bank uses the same coefficients at positions P+u,P+u+1,P+u+2. Here 0≤u≤P−3. In particular, **keep the same block index in the two banks**; subtracting P from E and then counting a second, independent block for the mixed bank could miss a shared row.

Put s=floor(c/Q), d=floor(E/Q). For each s, let D_s be the set of d for which this pair occurs. Let N=sum_s |D_s| and let R count the total number of runs of consecutive integers among the sets D_s, each s considered separately. Then under the same actual anchor and finite gap cap, a proposed failing route must satisfy
```
N + R >= 3933.
```
This is in addition to the occupied-block bound 2B+X≥3933, not a replacement for it. In the special case of one high origin and a single contiguous run of occupied depth blocks, it forces at least **3,932 distinct blocks**, instead of 1,967 from the earlier no-crossings bound.

## Proof

In both banks every exception coming from a free ordinary corner on pair (s,d) has high row vector t↦binom(s,d−t) or t↦binom(s,d−1−t), according as the low subtraction does or does not borrow. This follows by Lucas with digits of size Q, since every physical low read in either selector lies in [0,Q). The final two positions of each half are discarded just as in the existing proof. Even after XORing all the corners, the sum in each bank belongs to the row-factor span indexed by (s,k) with k in D_s ∪ (D_s−1). For each finite set D_s, the size of that union is exactly |D_s| plus its number of consecutive runs: shifting by one adds precisely the predecessor of the first element of each run. The two banks therefore contribute at most 2(N+R) rank in total. This uses only a dimension upper bound for each bank; it does not assume their ranks add when physically stacked. Cropping either bank to its actual row count does not increase the bound.

The paired rank tariff requires at least 7,865 rank in total from the retained free contributions. The same lower bound applies whether the free term is represented by merged rational endpoints or by the exactly equal sum of its ordinary turn atoms. Hence 2(N+R)≥7865, as claimed. Also N=B+X because a physical degree block can meet at most two consecutive high origins along the actual path. In that notation the added condition is B+X+R≥3933. Many turns packed into long consecutive runs with no origin change are therefore cheaper than the per-block count alone would allow.

This is a route restriction in the calibrated range, not an arithmetic exclusion or a proof of Gilbreath.
