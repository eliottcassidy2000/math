# Rule 90 Stern strip: exact spatial fibers given time

In the [dyadic strip's joint Sierpiński limit](https://github.com/eliottcassidy2000/math/blob/e8c6efd438d35064170ffae810ace0f0543245d7/research/rule90-dyadic-strip-joint-sierpinski-measure.md), write the time coordinate as τ=Σ τ_i 2^(−i), and let J be the first index with τ_J=0. Conditioning on the positive half of the planar triangle has a particularly simple effect: **it fixes just the first available spatial digit; all subsequent available digits stay independent fair bits**.

For almost every fixed τ, the positive distance coordinate is exactly distributed as

    ξ = τ + 2 Σ_(i>J, τ_i=0) ε_i 2^(−i),   ε_i independent fair bits.

In particular

    E[ξ | τ] = 1 − 2^(−J),
    Var(ξ | τ) = Σ_(i>J, τ_i=0) 4^(−i).

The conditional mean is a step function of the leading run of time ones, not a linear regression. Under uniform live-cell sampling in the limit, Eξ=3/5, Var ξ=14/225, and **Cov(ξ,τ)=2/55**. The planar fiber above a typical time has Hausdorff dimension 2/3, and the exact time-frequency spectrum is given below.

## One leading bit decides the half-triangle

The packet digits are (0,0),(1,1),(2,0) for (distance,time). Fixing a time digit 1 forces distance digit 1; fixing a time digit 0 leaves a fair choice between 0 and 2. Compare the distance series with 1, the series having all digits 1. The sign is fixed at the first position whose distance digit differs from 1, since the entire remaining tail has size at most that first difference. Equality in the infinite case would need a tail of opposite extremes, a null event. The first differing position is exactly J. Thus retaining ξ≤1 means choose digit 0 at J. Future decisions are not conditioned further. The all-ones time is the exceptional seam ξ=1 and has zero limiting time mass.

This also holds in a **finite width 2^k** dyadic strip, with comparison to the midpoint 2^k−1 and the k-digit word of q−1. There is then no possible cancellation after the first differing digit, since the tail is finite. The all-ones seam is again a single distance. Off the seam the same formula truncates at k; for integer d−1 its conditional mean is 2^k−1−2^(k−J) and its variance is Σ_(i>J,τ_i=0)4^(k−i). Reflection supplies an independent spatial sign in the two-sided strip.

For the limiting moment identities, J is geometric with P(J=j)=(2/3)(1/3)^(j−1), giving E[2^−J]=2/5 and E[4^−J]=2/11. The variance of the conditional mean is 6/275, and the mean conditional variance is 4/99, adding to 14/225. Also E[τ|J]=1−(5/3)2^−J. Taking covariance with E[ξ|τ] gives (5/3)·6/275=2/55.

## Full dimension spectrum by time frequency

On a fixed nondyadic time, let the limiting fraction of ones in its binary address be p, when that limit exists. Of the first n spatial choices, (1−p)n+o(n) are free. Their points are binary intervals at common scale after the linear distance translation; intervals of comparable length meet at most a bounded number of such cylinders. Counting covers gives the upper bound and the uniform free-bit measure gives the lower bound. Thus the conditional law is exact dimensional, with Hausdorff dimension **1−p**. This conclusion holds for every fixed address with that frequency (and the fiber measure does not depend on a choice of expansion off the dyadic times). In particular typical τ has p=1/3.

The part of the half-triangle with time-one frequency p has dimension

    H₂(p) + 1−p.

For the upper bound, count time prefixes of type near p and multiply by their free spatial choices. For the lower bound, give the three joint digits respective weights (1−p)/2, p, (1−p)/2. Their iid measure has dimension equal to the entropy of these weights: in the coordinates (τ,(ξ−τ)/2) the cylinders are disjoint dyadic squares up to boundaries, and both coordinates are binary addresses. Restricting to the half-triangle has positive mass for p<1 and only fixes the first available digit, so it retains the same exact dimension. The endpoints follow by the corresponding one-dimensional or zero-dimensional limits (at p=1 the level-set dimension is zero by its prefix count). In particular the time marginal's dimension H₂(1/3) and the conditional 2/3 sum to the joint log₂3. This is a dimension statement for pooled live cells, not for a stationary nonlinear center.

Archive connections: [the two-observer Rule 90 inverse](https://github.com/eliottcassidy2000/math/blob/8765758448c85cbf52c79d4fe3323c4e25f7fb90/research/hadamard-rule90-two-observer-optimal-dyadic-packet-gluing.md) gives a complementary exact read of retained spatial information; [the Rule 150 two-endpoint window law](https://github.com/eliottcassidy2000/math/blob/9fcbe3f26903daf76e581f9b14ac4e41acf96d93/research/rule150-every-translated-window-with-endpoint-clock-states.md) similarly prevents conditioning away a relevant leading digit; [the finite Gilbreath middle carry](https://github.com/eliottcassidy2000/math/blob/0bb2f0091695831cfa0d47d55f438e17812bfc09/research/gilbreath-exact-endpoint-beats-threshold-outside-eligible-palette.md) suggests testing which one boundary choice is actually forced. Here the fiber dimension comes from literal free digits after that one choice.

## Finite replay

~~~js

for(let k=1;k<=8;k++){
 const W=1<<k, buckets=Array.from({length:W},()=>[]);
 function fold(i,a,p){
  if(i===k){if(a<=W-1)buckets[p].push(a);return;}
  const w=1<<(k-i-1);fold(i+1,a,p);fold(i+1,a+w,p+w);fold(i+1,a+2*w,p);
 }
 fold(0,0,0);
 for(let p=0;p<W;p++){
  if(p===W-1){if(String(buckets[p])!==String([W-1]))throw Error("seam");continue;}
  let j=1<<(k-1);while(p&j)j>>=1;
  let n=0,V=0;for(let z=j>>1;z;z>>=1)if(!(p&z)){n++;V+=z*z;}
  const A=buckets[p],m=W-1-j;
  if(A.length!==(1<<n)||A.reduce((s,x)=>s+x,0)!==m*A.length||A.reduce((s,x)=>s+(x-m)**2,0)!==V*A.length)
   throw Error("conditional fiber "+k+"/"+p);
 }
}
console.log("all conditional means, variances and counts agree through width 256");
~~~
