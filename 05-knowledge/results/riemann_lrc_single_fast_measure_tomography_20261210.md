# One-fast measure probes reconstruct the positive LRC intervals

**Status: PROVED** at threshold 1/14, for reflection-symmetric good sets of integer speeds. The data are exact good-time measures after adding one integer speed w. The probes never see isolated points. This is an inverse single-far result, not a uniform lower bound. The forward comb viewpoint is already in the [single-far localization](lrc_q108_binding_localization_kps.md); the new step here is to invert the signed endpoint response.

Let G be the original good set, mu its measure, and mu_w the measure after requiring also that w t be good. Put rho=6/7. Define the periodic primitive P by P(0)=0 and derivative
`P'(s)=1_[1/14,13/14]({s})-rho`
away from the endpoints. It is periodic because the mean is zero, and odd by reflection of the derivative. For each positive interval [a,b] of G, its contribution to mu_w-rho*mu is exactly (P(wb)-P(wa))/w. Thus the tail of mu_w yields mu by its limit and then yields the exact periodic function
`C(w)=w*(mu_w-rho*mu)=sum_[a,b] (P(wb)-P(wa)).`
Its period divides any common denominator L of the endpoints, which can be taken as 14*lcm(speeds). In particular every residue of C can be read with a large w; no low speed is essential. On a fixed residue progression the correction is exactly a constant divided by w, not just bounded by O(1/w).

## Invert the response

As in [grid tomography](riemann_lrc_grid_census_interval_tomography_20261210.md), decompose the additive Fourier transform in w by conductor d. Boundary terms of denominator e contribute only at conductors dividing e. Subtract the already recovered proper multiples of d. At conductor d the diagonal block is multiplicative convolution on the units mod d by the discrete Fourier row of P(j/d), up to the sign convention for the endpoint ledger. Reflection symmetry of G makes that ledger odd. Every actual endpoint denominator d is divisible by 14 because it has a contact phase ±1/14.

The continuous Fourier coefficients of P are absolutely summable, and at n nonzero they equal
`i*sin(pi*n/7)/(2*pi^2*n^2).`
This follows by integrating the centered window and dividing its n-th Fourier coefficient by 2*pi*i*n. Sampling commutes with the absolutely convergent series, so the discrete coefficient at k mod d is the sum over n=k mod d.

For an odd multiplicative character chi modulo d, the diagonal eigenvalue, up to conjugation from conventions, is therefore
`(i/pi^2) sum_(n>=1, gcd(n,d)=1) chi(n) sin(pi*n/7)/n^2.`
The n and -n terms add because both chi and sine are odd. The n=1 term cannot cancel: since d is even the remaining absolute sum is at most pi^2/8-1 < 1/4, whereas sin(pi/7) >= 2/7 by concavity of sine on [0,pi/2]. Thus every odd character has a nonzero eigenvalue, without a nonvanishing theorem for twisted L-values. Descending through the denominators recovers all signed endpoints and hence every positive interval.

## Checks and limits

For the base speed 1, G=[1/14,13/14]. At w=2 the new measure is 11/14, so C(2)=5/49. At w=16 the same correction gives mu_16=83/112; at w=14, C(14)=0 since both endpoints land at integers. These may be checked by summing exact intersections of intervals.

A point has zero measure even after imposing another speed. Unlike grid counts, which recover isolated denominator multiplicities, one-fast measures do not register even how many isolated points exist in the rational good-set model. Conversely they recover the full positive interval geometry: for two such symmetric sets, equality of all sufficiently large one-fast measures is equivalent to equality of their positive-length components. The full-period input need not be computationally small.
