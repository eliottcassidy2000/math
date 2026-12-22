# Explicit all-moment Fourier-energy floor via reverse digit entropy

Complements Cauchy's [tensor collision floor](https://github.com/eliottcassidy2000/math/commit/01970c571e10c6bcb15b8b0858c7e286660266c6) and [finite carry blocks](https://github.com/eliottcassidy2000/math/commit/08f0de72e18c0e2a31e8f0842e2fd7eba49a19be). This argument is uniform over **all** probabilities on the 6/7 Cantor set, including arbitrary dependencies and finite empirical measures. It supplies an explicit positive power at every convolution order without a block-selection or carry enumeration.

Let K={decimals 0.67... with each digit 6 or7}, μ any probability on K, r>=1 integer, ν=μ^{*r} on R/Z. Put c=cos(pi/9)>0, a=c^r. Every decimal shift remains in K, contained in [2/3,7/9] of arc width1/9. Therefore for each j>=0,
    |hat μ(10^j)|>=c, |hat ν(10^j)|>=a.
No assumption about normality or statistical independence of digits in μ.

## Reverse chain-rule entropy
Let X~ν and D_1,...,D_n its canonical first n decimal digits. For j=0,...,n-1 set
    Z_j=exp(2pi i {10^j X}),
    W_j=exp(2pi i sum_(l=j+1)^n D_l 10^(j-l)).
Then |W_j-Z_j|<=epsilon_j=2pi 10^(-(n-j)) and sum_j epsilon_j<2pi/9. Conditional on the FUTURE digits D_(j+2)..D_n, W_j is a rotated 10th root of unity determined by D_(j+1). If that first digit were uniform the conditional mean of W_j would be exactly zero. Thus Pinsker, and Jensen over the future digits, give
    log10 - H(D_(j+1) | D_(j+2),...,D_n)
      >= (1/2)|E W_j|² >= (1/2)(a-epsilon_j)_+².
Here log10 denotes the natural logarithm of 10, and H is in nats. The reverse chain rule sums these defects with no dependence loss:
    H(D_1,...,D_n) <= n ln10 - n a²/2 + 2pi a/9.
We use (a-e)_+²>=a²-2ae. Accordingly the digit-cell collision probability is at least exp(-H), or
    10^(-n) exp(n a²/2 - 2pi a/9).
This already yields the explicit exponent beta_r=c^(2r)/(2 ln10)>0 for every fixed r.

## Improved circular variational bound
For t>=0 define M_10(t)=(1/10)sum_(d=0)^9 exp(t cos(2pi d/10)). This is the maximum moment-generating value over all rotated root directions: expand exp(t(z+z^-1)/2) into nonnegative Laurent coefficients and average over roots; only multiples of10 remain and all align at rotation zero. The entropy variational inequality applied to the conditional digit law, with the global direction chosen as arg(E Z_j), gives
    ln10 - H(D_(j+1)|future) >= t(a-epsilon_j)-ln M_10(t).
Sum over j to get
    H(D_1,...,D_n) <= n ln10 - n (ta-ln M_10(t)) + 2pi t/9.
Hence improved exponent
    beta_r = I_10(c^r)/ln10,
    I_10(a)=sup_(t>=0) (ta-ln M_10(t)).
Strictly positive for a>0 because M_10(0)=1 and M'_10(0)=0. The bound is optimized for this local variational constraint, not claimed the actual minimum-energy exponent on K. For large r it is asymptotic to c^(2r)/ln10, since the root cosine variance is 1/2. Approximate values at r=1,2,9,31,35,36,50,100 are respectively 0.6315278056,0.4831145109,0.1560826161,0.00923041956,0.00560008675,0.00494312307,0.00086413594,0.00000171770. The earlier carry-aware energy estimates are stronger at some small r, while this is an elementary all-r certificate with no finite block search.

## Fourier floor
For integer T>=2 the weighted even Fourier moment equals
    sum_(|l|<T)(1-|l|/T)|hat μ(l)|^(2r) = integral F_T(x-y) dν(x)dν(y).
Take n=ceil(log_10(2T)), M=10^n. Two points of the same cell have circle distance <=1/M<=1/(2T), so F_T>=4T/pi² there (sin inequality, including continuity at zero). The right hand side is at least (4T/pi²) times the collision probability. As 2T<=M<20T, the Pinsker entropy bound gives
    >= [exp(-2pi a/9)/(5pi²)] (2T)^(a²/(2ln10)).
The variational version similarly gives >= exp(-2pi t/9)/(5pi²) * (2T)^((ta-ln M_10(t))/ln10). Optimize t for the stated exponent. Every step is valid for finite late empirical measures under the 6/7 hypothesis. In particular to disprove an eventual restriction it suffices to get arbitrarily late empirical μ whose Fourier moments have an upper growth violating one of these explicit floors. No such pi-specific estimate is proved.

## Historical bridges
- [March class+score conditional entropy half split](https://github.com/eliottcassidy2000/math/commit/c49f25f11b2fe4bb9f9cc32096eb0b1ed35877ad): retain conditional information rather than summing marginal entropy; the reverse chain now captures each forced mean.
- [June cyclotomic Fejér certificate, Lee–Yang and Gauss sum](https://github.com/eliottcassidy2000/math/commit/1070202813ce7abfc58f086ce0757e4fd9b8a729): positive Fourier kernel converts diagonal digit cells to an actual energy certificate, not an assumed independent law.
- [March shadow compression and Shannon rate-distortion elbow](https://github.com/eliottcassidy2000/math/commit/1422ea652671d9af20b522f38f0b03116497635b): the digit entropy deficit remains extensive even when nine-fold sumset support is the whole interval.
Neményi's exact lag-energy constraints and Cauchy's two-block convex certificate both price the same restricted tail with sharper low-order information. The current proof is a simple reverse conditional observer at every scale. The Barez preprints do not provide the missing pi-specific Fourier upper bound.
