# The mesoscopic fifth term survives between fixed and linear exponents

The [fixed exponent sign](https://github.com/eliottcassidy2000/math/blob/30732a691d963f5e07c26dcb4ae6920626c5b60c/research/weil-gilbreath-gaussian-tail-positive-sixth-and-zero-quintic.md) and the [linear exponent limit](https://github.com/eliottcassidy2000/math/blob/9fc5b5472b9b6385010f1b2f1a7422cd92a65bf4/research/cauchy-gilbreath-tail-zero-growing-exponent.md) use different expansions. The latter limit actually has O(1/k) location error uniformly down to p=1, if the comparison is made after extracting the boundary terms rather than bounding atoms and smooth decline separately.

Let lambda=p/k. For 1≤p≤k, the unique smooth zero in the Gaussian model cell has
```
u_k = (1/lambda) log(sinh(lambda/2)/(lambda/2)) + O(1/k),
```
with fixed-atlas uniform constant. Consequently whenever k^(4/5)≪p≪k,
```
u_k − p/(24k) + p³/(2880 k³)  ~  p⁵/(181440 k⁵)  > 0.
```
This is the positive fifth-order deviation from the first two terms of the **mesoscopic** law, not a uniform remainder estimate for the fixed-p series with all its lower-degree coefficients.

## Uniform comparison

Put b(x)=dist(x,Z), and use parameter U=s(k+x) on x≥0. Use the fixed atlas constants alpha=−s² Delta''(s)/2 and H(U)=MU−G(U). For the entire tail,
```
k H(s(k+x))/alpha = b(x)²/(1+x/k) + O(k/(k+x)²)
```
uniformly. To see this, expand the two adjacent branch deficits at s. Each has lead alpha times the distance to its own integer count squared divided by k+x. Each has the displayed uniform error before choosing the smaller. Taking the minimum preserves the error even in the moving switch strip. Near a possible first zero, restrict to 0≤u≤1/4, where the left branch is active for large k. Its normalized derivatives are k H/alpha=u²+O(1/k) and ks H'/alpha=2u+O(1/k), uniformly there.

By integration by parts the exact tail is f(D)H'(D)−f'(D)H(D)−integral_D^infinity f''H, p>0 and f(U)=U^(-p). Divide by alpha (sk)^(-p)/(sk). Its first two terms become e^(-lambda u)(2u+lambda u²) + O(1/k), since p≤k and u is bounded. The third term in these units is minus
```
(p(p+1)/k²) integral_u^infinity (1+x/k)^(-p-2) [kH(s(k+x))/alpha] dx.
```
Replacing the square bracket by its leading term costs O(p/k²)≤O(1/k): the error integral is bounded by a constant times 1/(p+3). Replacing the combined weight (1+x/k)^(-p-3) by e^(-lambda x) then costs O(1/k). Indeed its L1 error is O(k/p²). For 0≤x≤k put y=x/k; the pointwise error is bounded by a constant times (p y²+y)e^(-p y/2), and integration costs O(k/p²). Above k each integral is O(k 2^(-p)/p), an acceptable bound. Finally replacing p(p+1)/k² by lambda² costs O(1/k) because the exponential integral is O(1/lambda). The resulting limiting expression with uniform error is
```
e^(-lambda u)(2u+lambda u²) − lambda² integral_u^infinity e^(-lambda x) b(x)² dx.
```
The periodic function b² has distributional second derivative 2 dx minus atoms of weight 2 at half-integers. Integrating by parts again rewrites the expression as
```
2 [e^(-lambda/2)/(1−e^(-lambda)) − e^(-lambda u)/lambda].
```
The two singular pieces as lambda tends to zero must stay paired. The derivative in u is 2 e^(-lambda u), uniformly bounded below here. The limiting zero is in [0,1/4] (for example log(sinh z/z)≤z²/6 for z≥0, by its product expansion or by coth z≤1/z+z/3). The true tangent tail is negative by the strictly positive deficit kernel, and the finite tail increases on the first branch. The uniform error thus gives O(1/k) error in the zero. Expand log(sinh z/z)=z²/6−z⁴/180+z⁶/2835+O(z⁸) to obtain the mesoscopic sign. None of this supplies a bound for actual prime gaps.
