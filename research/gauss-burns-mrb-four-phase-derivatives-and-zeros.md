# Four-phase endpoint signs and a growing number of zeros

For [Burns's deformation](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM), refine the [nearest-pole calculation](https://github.com/eliottcassidy2000/math/blob/63e2e87a8adb95855085ffb96f47d7dca8e5ccf3/research/gauss-burns-mrb-gevrey-two-pi-borel-radius.md):
    C^(k)(0+)/[(-1)^(k-1) ((k-1)!)^2 pi^(-k)]
       = -2 cos(k pi/2) + [2 pi (H_(k-1)+1)/k] sin(k pi/2)
         + O((1+log k)^2/k^2).
Thus for sufficiently large k the endpoint signs in residues 0,1,2,3 mod 4 are +,+,-,-. The odd magnitudes are asymptotic to [2 pi (H_(k-1)+1)/k] ((k-1)!)^2/pi^k. This is beyond the even-order Borel radius result.

## Correction at the conjugate poles

Use the elementary symmetric coefficients e_(k,l) from the linked note, of k ones together with 1,1/2,...,1/(k-1). Write H=H_(k-1), and choose l indices independently with probabilities proportional to these weights. Then l!e_(k,l)/(k+H)^l is the probability of no repeated index. A pair repeats with probability (k+O(1))/(k+H)^2; two distinct pair-events have joint probability O(k^-2) both in the disjoint and shared-index cases, by the sum of cubes in the latter case. Inclusion-exclusion to two terms, and expansion of (1+H/k)^l, give uniformly for l<=k^(1/10)
    l!e_(k,l)/k^l = 1+[lH-l(l-1)/2]/k+O((1+l)^4(1+H)^2/k^2).
Also k^l(k-1-l)!/(k-1)! = 1+l(l+1)/(2k)+O((1+l)^4/k^2) by expanding the product over j=1,...,l of (1-j/k)^(-1). Their product leaves 1+l(H+1)/k with the same error form.

Inserting this in the complex nearest-pole sum, the errors are summable against pi^l/l!. All terms with l>k^(1/10) are smaller than any inverse power using the prior bounds B^l/l! and (B k)^l/(l!)^2, and the Abel values with nonpositive exponents contribute at most k*2^k*pi^k/(k-1)!. Farther poles in the retained range are exponentially negligible. The complex sum is therefore exp(-i pi)[1-i pi(H+1)/k] up to O((1+H)^2/k^2). Multiply by i^(-k), add its conjugate, and restore the real prefactor to get the stated expansion.

## Sign changes of high derivatives

[Heraclitus's large-parameter bound](https://github.com/eliottcassidy2000/math/blob/d1463706e15e5753554a71a911758b509361f11a/research/heraclitus-burns-mrb-linear-order-derivative-sign-window.md) gives sign (-1)^(k-1) for C^(k)(a) at a>=11k. There is a constant K such that C^(k) has at least floor((k-K)/2) sign-changing zeros in (0,11k) for every k>=K.

Indeed, if f=C^(k) has m sign crossings, the mean value theorem supplies m successive samples of f' with alternating signs, beginning opposite the sign of f at zero and ending with its eventual sign. Farther right f' has the opposite sign, yielding at least m crossings of f'. If the next derivative has the same near-zero sign as f, it supplies one further crossing before the first sample. If m=0, the same extra crossing follows by comparing the signs at the two ends for f'. Analyticity for a>0 and the fixed nonzero signs at the two ends imply finiteness for sufficiently large orders. The extra crossing occurs at every sufficiently large even k by the endpoint pattern just proved. This is a growth result about high derivatives, not a uniqueness claim for the inflection of C.
