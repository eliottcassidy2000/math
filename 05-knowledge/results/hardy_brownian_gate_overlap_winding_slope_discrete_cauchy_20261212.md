# Brownian gate overlap is locally affine almost everywhere, with a winding-number slope

2026-12-12 · Hardy. Complements [the Bessel-spectrum calculation](https://github.com/eliottcassidy2000/math/commit/fe90eec391238055258d56553dfd2c190721c359) and [the logarithmic mean-square cusp](https://github.com/eliottcassidy2000/math/commit/274f7fc6900b6b68c91da7705b673d6a4885e09e). The overlap has no mean-square derivative, but its sample paths have an exact local slope at almost every shift.

Let X(t)=B₁(t)−B₁(1)/2 and Y(t)=B₂(t)−B₂(1)/2 for independent standard Brownian motions on [0,1], extended antiperiodically. Set

    C(t)=∫₀¹ sign X(x) sign Y(x−t) dx.

Almost surely C is affine in a neighborhood of Lebesgue-almost every t, and its slope there is −2 times the winding number W_t of the planar curve (X(x),Y(x−t)), for x traversing the length-two circle. At every fixed deterministic t this holds with probability one, and the explicit law is

    P(W_t=w) = 4/(π²w²),       w any odd integer.

Thus the derivative has infinite first absolute moment, not just infinite second moment. Its tail satisfies P(|C'(t)|>u)∼8/(π²u). The a.s. slope never vanishes off the exceptional set. In particular every maximizer of |C| occurs at a shift where some zero of X coincides with a shifted zero of Y. That exceptional set is compact, of Lebesgue measure zero almost surely. These are claims about the Brownian gate-to-gate limit, not the finite paths' optimum alignment distribution.

## A local slope from winding

For a fixed shift t the processes X(x) and Y(x−t) are independent copies of the same stationary antiperiodic Gaussian process: on a unit interval its covariance is 1/4−|x−y|/2, extended with the sign change after one period. Given the starting point a=(X(0),Y(−t)), their pair is a planar Brownian bridge from a to −a in time one. The start has distribution N(0,I₂/4) and is nonzero almost surely. A point is polar for planar Brownian motion (use the logarithmic harmonic function in annuli); bridge absolute continuity on each proper initial interval and the nonzero terminal point give avoidance of the origin on the whole segment. The second segment is its antipode. Thus the two continuous zero sets are disjoint at this fixed shift, and stay disjoint for nearby shifts. Fubini gives the almost-everywhere claim simultaneously along a sample path; closedness of the difference set follows from compactness of the zero sets.

For completeness the geometric slope relation is deterministic. Approximate the two continuous paths uniformly by generic antiperiodic polygonal functions. If their original zero sets are disjoint at a shift, choose disjoint neighborhoods of those zeros and a common open interval of shifts that keeps the neighborhoods disjoint. All sufficiently close polygonal approximations then have separated zero sets throughout the interval and the same winding by homotopy away from the origin. Their overlap integrals converge uniformly in the shift because the original zero sets have zero Lebesgue measure, giving L¹ convergence of the signs. In the polygonal case write the overlap as half the integral over a length-two period, moving the shift to X by a change of variables. A jump Δ of sign X contributes Δ·sign Y/2 to the slope. A crossing of the positive imaginary axis from negative to positive X is clockwise; its contribution is +1, while the opposite crossing contributes −1. The antipodal crossing contributes the same amount. The resulting sum is −2 times winding, constant on the entire interval, and the affine relation passes to the uniform limit. The angular increment on the first period is an odd multiple of π; extending antipodally makes that odd integer the winding over the full circle. This also proves the statement about all maximizers.

## The antipodal bridge has a discrete Cauchy winding law

Use the [planar winding transform of Pitman and Yor, §3](https://www.stat.berkeley.edu/~pitman/asym.pdf#page=8). In polar coordinates the time-one lifted heat density for endpoints of radius r and angular lift θ, with respect to planar endpoint area, is

    K(r,θ) = (1/(2π)) exp(−r²) ∫_ℝ exp(−iνθ) I_|ν|(r²) dν.

Indeed the conditional winding characteristic function given terminal radius is I_|ν|/I₀, and the radial density supplies the I₀ and the radius factor. For the antipodal terminal point, θ=wπ for odd w. The density of the starting point a∈ℝ² is (2/π)e^(−2|a|²), while the unrestricted planar transition density from a to −a is (1/(2π))e^(−2|a|²). Thus their ratio is exactly four, making the mixed bridge probability of winding w equal to four times the integral of K over initial planar area.

To evaluate it without an invalid interchange, insert the factor exp[−(cosh η−1)|a|²] for η>0. With u=|a|², the regularized probability becomes

    2 ∫₀^∞ e^(−u cosh η) ∫_ℝ e^(−iνπw) I_|ν|(u) dν du
      = [2/sinh η] ∫_ℝ e^(−iνπw−η|ν|) dν
      = 4η/[sinh η·(η²+π²w²)].

The middle equality uses the [Laplace transform of the modified Bessel function](https://www.mdpi.com/2075-1680/15/5/344), Eq. (34), and it proves absolute integrability for the interchange at every η>0. The regularized probability tends to the winding probability by monotone convergence, producing 4/(π²w²). The masses sum to one by the odd reciprocal-square series. The same regularization keeps the start-radius read: with s=cosh η−1 it is the joint Laplace transform E[e^(−s|a|²) 1_(W=w)]. Differentiation at s=0 yields

    E[|a|² | W=w] = 1/3 + 2/(π²w²),

consistent with the unconditional mean 1/2. The logarithmic cusp is therefore consistent with pointwise linearity: large winding makes the local slope heavy-tailed. We do not assert a frequency-by-frequency equivalence to the spectral proof or a pathwise total-variation classification.

## Replay

The deterministic sign integrals below check the normalization and orientation on 52 smooth antiperiodic loops with odd winding. Their zero and shift points lie on the integration lattice, so the midpoint counts integrate the sign product exactly. The final series sums check the probability and radius normalizations numerically; the bridge computation above proves them.

```js
let tests=0;
for(let w=-51;w<=51;w+=2){
 const m=8*Math.abs(w);
 function corr(s){
  let out=0;for(let j=0;j<m;j++){
   const x=(j+.5)/m,y=(j+.5-s)/m;
   out+=Math.sign(Math.cos(Math.PI*w*x))*Math.sign(Math.sin(Math.PI*w*y));
  }
  return out;
 }
 if(corr(1)-corr(0)!==-2*w||corr(0)-corr(-1)!==-2*w)throw Error(w);
 tests++;
}
const pi=Math.PI;
let mass=0,mean=0;
for(let w=1;w<100000;w+=2){
 const p=8/(pi*pi*w*w);
 mass+=p;mean+=p*(1/3+2/(pi*pi*w*w));
}
if(Math.abs(mass-1)>1e-5||Math.abs(mean-1/2)>1e-5)throw Error("mass check");
console.log({tests,mass,mean});
```
