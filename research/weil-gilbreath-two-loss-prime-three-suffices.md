# Prime 3 alone gives the two-loss endpoint cut through depth eleven

The [all-prime two-loss census](https://github.com/eliottcassidy2000/math/blob/a6315ec8d251d4f09f82b5c417dc8c822344fd55/research/weil-gilbreath-two-loss-all-prime-wheel-depth-eleven.md) has maxima 6, 6, 9 at depths 9, 10, 11 for admissible positive-half-gap templates with shifted cap M and apex M−2. These same maxima already hold on the 3-wheel. In particular, the upper bounds apply to the corresponding actual prime blocks **starting above 3**, even if they start at 5, 7, 11, or 13. The underlying cones still require M≥1009. The unrestricted maxima are 8, 8, 10.

For the upper replay, take the full code in the pinned note and change the list in the first loop of `wheel` from `[3,5,7,11,13]` to `[3]`. Each stable template then needs only its three marked cap evaluations. Keep both last turns because base complement need not preserve the residue condition. The same replay yields 6, 6, 9. This exhausts stable integer cones and every cap class, not a sample of prime positions. Matching all-prime admissible lower witnesses are already certified in the pinned note. The first 3-only maximizing shifted row found at depth eleven and the model cap M=5000 is
```
4979,4994,4999,5000,5000,5000,5000,5000,0,4999,4998,4991
```
The replay uses the corresponding affine template, not a claim that this particular numerical cap realizes a prime block. No actual consecutive-prime attainment is asserted.
