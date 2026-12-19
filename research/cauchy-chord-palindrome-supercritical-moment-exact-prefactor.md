# Exact prefactor for supercritical chord-gap moments

For the [normalized balanced chord-palindrome gap Y_m](https://github.com/eliottcassidy2000/math/blob/c6318661d97a7adc18c7e9c46cd6795127339639/research/cauchy-chord-palindrome-fractional-moments-and-macroscopic-saddle.md), the exponential moment rate above order 1 can be sharpened to an asymptotic equivalent. Set x=2^p>2, R=x²/[4(x−1)], and let Z_v have independent binary digits with probability v of 1:
```
Z_v = sum_(j>=1) 2^(−j) ξ_j,     P(ξ_j=1)=v.
```
Then
```
E[Y_m^p] ~ 2 sqrt(pi m) R^m [
  x^(−1) E[Z_(1/x)^p] + (1−1/x) E[Z_(1−1/x)^p]
].
```
In particular, **E[Y_m²] ~ sqrt(pi m) (4/3)^m**. The coefficient is a biased binary-prefix moment, not the uniform-prefix factor from the unweighted limiting distribution.

## Proof

The carry notation and exact affine formula come from the [binomial rank screen](https://github.com/eliottcassidy2000/math/blob/0957ebf16a6f92d330282a0883c37604a2a08eaa/research/chord-palindrome-pruning-binomial-rank-screen.md). Type (a,b) has a>=1, b>=0 with suffix 0 1^a 0^b. After stripping the leading 1 the unchanged prefix has m−a−1 ones and m−b−1 zeros. Its conditional distribution is uniform given those counts. Let Z be this stripped prefix interpreted as a binary fraction. The affine formula and its constant bound from the rate proof imply
```
Y_m / 2^(a−1) = (1+o(1)) Z + o(1)  for a→∞, b fixed,
Y_m / 2^b     = (1+o(1)) Z + o(1)  for b→∞, a fixed,
```
whenever the stripped prefix length tends to infinity. Indeed the coefficient of Z is S(a−1,b) before division by the corresponding carry scale; the normalized constant term is bounded by a constant times 2 to minus the unchanged prefix length after division. On the side a−1>=b the first normalized gap is bounded uniformly; on the complementary side the second is bounded uniformly.

Write rho=1−1/x. For fixed b and the long-ones side put l=m−a−1 and z=m−b−1. Multiplying the pivot count by the dominant scale to the pth power gives
```
binom(z+l,l) x^(m-l-2).
```
After factoring out x^(m−2)rho^(−m+b), the remaining weights are exactly a negative binomial distribution with parameters m−b and rho. It concentrates at l/m→1/(x−1). Thus the long-ones side condition holds with probability tending to one, since x>2, and the conditional density of ones in the prefix tends to 1/x. Finite initial digits of the fraction converge by sampling without replacement to the independent biased digits; truncating after J digits has deterministic error <=2^(−J). Hence the weighted pth moments converge to E[Z_(1/x)^p]. The uniform bound on that side gives domination for summing fixed b: the remaining weights are rho^b and sum to x. This yields contribution x^(m−1)rho^(−m) E[Z_(1/x)^p] before dividing by the number of adjacent pairs, asymptotically.

For fixed a on the long-zeros side, use l=m−b−1 and z=m−a−1. The scale factor is x^(m−l−1) instead; the prefix ones density tends to rho. The remaining weights rho^a start at a=1 and sum to x−1. Thus the contribution before normalizing is x^(m−1)rho^(−m)(x−1)E[Z_rho^p]. Both binomial reweightings may be extended to all l>=0 by setting the normalized gap to zero off its valid side; negative-binomial concentration makes this discarded portion asymptotically negligible for each fixed short run. The uniform bound and summable geometric tails justify summing the two asymptotics.

Finally divide by binom(2m−1,m−1)−1 ~ 4^m/(2 sqrt(pi m)). For p=2, E[Z_v²]=v²+v(1−v)/3, so the bracket at x=4 is exactly 1/2. This is a supercritical moment calculation for the adjacent-gap codebook, not a Chan–Pak coverage result.
