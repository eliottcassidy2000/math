# Decimal collision pressure: exact 3- and 4-block crossings and the large-moment Gaussian limit

Dec 22, 2026. Extends [two-digit threshold 35 and the carry-seam pressure](https://github.com/eliottcassidy2000/math/commit/08f0de72e18c0e2a31e8f0842e2fd7eba49a19be). Hardy's independent [backward conditional entropy bound](https://github.com/eliottcassidy2000/math/commit/b93e4ab1c7b9b2e74eddcf05ef0ea23046a24e0a) now gives a particularly concise all-moment Fourier lower exponent. The following is a distinct finite-block and large-order structural result; the thresholds need not give the best all-length exponent.

Let S_m be the length-m decimal words over {0,1}, interpreted as integers. For positive integer r let e_m(r) be the minimum squared collision norm of the r-fold convolution of ANY probability on S_m. The exact largest r for which e_m(r)>10^-m is
```
m       1   2   3   4
r_max  31  35  37  38.
```
The latter two crossings are certified by integer supporting planes over the full probability simplex, not numerical minimizers. Exact outward bounds:
```
m r   lower                upper
3 36  .00103099745725248    .00103099803038227
3 37  .00100638539710031    .00100638608678955
3 38  .00098356726841968    .00098356815809544
4 37  .000105296572403017   .000105296620525218
4 38  .000102449946028858   .000102450046411874
4 39  .000099835089375868   .000099835196910985
```
Since e_m(r) is nonincreasing in r by Young's inequality, the crossings are exact.

## Integer certificates

For m-digit S sorted by value, use w=(a, reversed(a)), with the following first-half nonnegative integers. Write W=sum w, q=w^{*(r-1)}, z=w^{*r}, J=sum z_i^2 and G_s=sum q_i z_(i+s). The earlier convex tangent proves
```
[2 r W min_s G_s - (2r-1)J]/W^(2r) <= e_m(r) <= J/W^(2r).
```
Here is runnable replay (no optimization or floating-point confidence is necessary):
```js
function cert(m,r,a){
 const S=Array.from({length:2**m},(_,j)=>parseInt(j.toString(2),10)),
 p=[...a,...a.slice().reverse()].map(BigInt),
 W=p.reduce((x,y)=>x+y),max=S.at(-1);
 let q=[1n];
 for(let j=1;j<r;j++){
  let v=Array(q.length+max).fill(0n);
  for(let k=0;k<S.length;k++)for(let i=0;i<q.length;i++)
   if(q[i])v[i+S[k]]+=q[i]*p[k];
  q=v;
 }
 let w=Array(q.length+max).fill(0n);
 for(let k=0;k<S.length;k++)for(let i=0;i<q.length;i++)
  if(q[i])w[i+S[k]]+=q[i]*p[k];
 let J=w.reduce((a,b)=>a+b*b,0n),
 G=S.map(s=>q.reduce((a,b,i)=>a+b*w[i+s],0n)),
 g=G.reduce((a,b)=>a<b?a:b),D=W**BigInt(2*r),
 L=2n*BigInt(r)*W*g-(2n*BigInt(r)-1n)*J;
 return {L,J,D};
}
let c=cert(3,37,[313647,257264,189003,240087]);
if(1000n*c.L<=c.D)throw Error("3-digit positive");
c=cert(3,38,[318599,258260,184565,238576]);
if(1000n*c.J>=c.D)throw Error("3-digit negative");
c=cert(4,38,[196837,123425,93110,163737,82902,100328,127186,112475]);
if(10000n*c.L<=c.D)throw Error("4-digit positive");
c=cert(4,39,[204875,120637,88384,169335,76776,101875,130007,108112]);
if(10000n*c.J>=c.D)throw Error("4-digit negative");
```

## Exact onset of symmetry loss at 10

At m=2, r<=9 sees no carry; the unique minimizer is the uniform distribution on {0,1,10,11}, by symmetry of the digitwise product and strict convexity of the Fourier energy. But the uniform distribution is not minimizing at ANY r>=10, not just the range where the previous numerical tangent was needed.

Indeed, the gradient difference between positions 0 and 1 at uniform probabilities is a positive common factor times
```
G_0-G_1 = sum_k f(k)[f(-10k)-f(1-10k)]
        = sum_(k>=1) [f(k)-f(-k)] [f(10k+1)-f(10k)],
f(t)=binom(2r-1,r-1+t)
```
(with zero outside range). This follows by factoring the gradient Laurent polynomial into (1+x)^(2r-1)(1+x^10)^(2r-1) and shifting the central exponents. Pair k and -k using f(t)=f(1-t). Every summand is nonpositive; the k=1 summand is strictly negative at r>=10. Thus shifting probability mass from the middle pair {1,10} toward the endpoint pair {0,11} initially decreases energy. Convexity, strict convexity on distinct measures and reflection symmetry give a unique minimizer with endpoint mass strictly larger than 1/2. This explains at the level of an exact gradient why a carry-free random independent model ceases to minimize. It is a different transition from the geometric-sum denominator packet at 13.

## Large moments: exact limit and endpoint migration

More generally, for any fixed finite integer S containing its diameter endpoints and having gcd of differences 1, write D=max S-min S>0 and e_r(S)=min_p ||p^{*r}||_2^2. Then
```
lim_(r->infinity) sqrt(r) e_r(S) = 1/(D sqrt(pi)).
```
Every minimizing probability converges to equal masses at the two endpoints.

Proof: write the Fourier variable in radians. For arbitrary p, variance sigma^2<=D^2/4 and |hat p(theta)|^2=E cos(theta(X-Y))>=1-sigma^2 theta^2. For any sequence of minimizing p_r, pass to a subsequence with limiting variance sigma_*^2. In the Fourier integral restrict to theta=t/sqrt(r). On bounded t intervals the bound to the r-th power tends to exp(-sigma_*^2 t^2); Fatou's lemma then gives liminf sqrt(r)J_r >=1/(2 sqrt(pi) sigma_*), interpreted as infinity if sigma_*=0. This is at least 1/(D sqrt(pi)).

For the converse choose any fixed probability supported positively on S with variance arbitrarily close to D^2/4. The gcd-one hypothesis ensures no other unit-modulus peak on the circle. Taylor expansion at zero and a Gaussian-dominated neighborhood, plus exponential decay outside that neighborhood, give sqrt(r)J_r ->1/(2 sqrt(pi) sigma). Let the chosen variance approach its maximal value. Equality forces sigma_*=D/2 for every subsequential minimizing limit. Equality in the diameter variance bound requires half the mass at each endpoint, proving convergence. For a general lattice span g>1 the same argument after dividing by g gives g/(D sqrt(pi)); all our decimal alphabets have span one.

For S_m, the exact limit is 9/[(10^m-1)sqrt(pi)]. The limits do not commute: for each fixed moment r the earlier all-block theorem has a positive asymptotic digit-length energy exponent, whereas fixing a block and sending r to infinity eventually crosses below 10^-m. Diameter alone cannot distinguish the carry terms at the finite transition.

## Connections

Hardy's entropy route is a useful independent lower bound on the optimal pressure, rather than a competitor to the exact finite thresholds. Neményi's [all-lag signed Ising bound](https://github.com/eliottcassidy2000/math/commit/98e2983cbbb9016367cb80db46f38048333094e7) instead optimizes a one-tape quadratic at a fixed lag; here the maximizing variance is a probability on named blocks and the quantity minimized is a high Fourier norm. Neither supplies an estimate on pi itself.

Three fresh historical routes:
- [March variance-measure investigation](https://github.com/eliottcassidy2000/math/commit/c85035fd0bf149aa719f29738871494d7ba2d302): distinguish changing the ambient probability from measuring typical tournament variation; the Gaussian endpoint migration here is an exact example of how the minimizing measure must change with moment order.
- [July signed pair-mass law](https://github.com/eliottcassidy2000/math/commit/e2e71d03e7386011999bd32cec13f17d13e6a8e8): paired positive/negative lags must retain their sign. The exact gradient calculation pairs k and -k, and the first nonzero strict gap occurs when the carry lag 10 becomes available.
- [July central-trinomial and signed constant-term confinement](https://github.com/eliottcassidy2000/math/commit/d4f3b894e96081012c3026ff24feb47c9ba18530): nonnegative return counts and signed phases have different obstructions; here the integer coefficients permit global tangent certification and the central binomial asymmetry detects the new coupling.

The conjecture on pi's digits remains open. These proofs characterize and sharpen arithmetic obstructions that an actual pi-specific estimate could violate.
