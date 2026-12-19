# The higher-full conversion factor has a Gaussian seam at growing width

For fixed (r≥2), let (B_r(m)) retain the complete prime powers in (m) whose exponent is at least r. Compare the whole-block read and the product of individual reads by
[
 R_{k,r}(n)=rac{B_r(prod_{i<k}(n+i))}{prod_{i<k}B_r(n+i)}.
]
Under the uniform marked CRT law, the centered (log R_{k,r}/sqrt{klog k}) converges to a centered normal law of variance
[
 V_r=sum_{a=r}^{infty}J(a)+r^2J(r-1),qquad
 J(a)=(2a+1)log(1+1/a)-2.
]
Here centering is by the **exact** CRT average before dividing. The same limit holds for actual starts chosen uniformly in **any** interval of H consecutive positive integers as (k	oinfty), (k=H^{o(1)}), uniformly in the interval location. In particular the block width need not be logarithmic in H. This extends the independent [r=2 Gaussian calculation](./erdos-powerful-block-growing-width-typical-gaussian-seam.md), for which (V_2=8log 2-logpi-4).

## Local variance and its threshold layer

At a prime p the conversion exponent is zero when the total block valuation is below r. Otherwise it is the sum of the individual valuations strictly below r. In particular it vanishes for p≥k, and it only depends on n mod p^r. For (p≤k/r) the threshold is always met and the exponent equals
[
 sum_{j=1}^{r-1}C_j-(r-1)C_r,
]
where (C_j) counts multiples of (p^j). Each separate count has range of length at most one, so the local exponent has range of length at most (2(r-1)). For (p>k/r), there are at most r hits, each contributing at most r−1. These uniform range bounds control the contribution of small primes and give Lindeberg.

Now fix p/k near a nonexceptional u∈(0,1). The probability of any (p^2) hit is at most (k/p^2), so it can be discarded in computing the limiting local variance there. The number of hits then has distribution (lfloor1/ufloor+operatorname{Bernoulli}({1/u})). If (u<1/r), the exponent is simply that count. If (1/r<u<1/(r-1)), only the value r contributes; its jump is r rather than one. Above that band the exponent is zero. Thus, by the prime number theorem on compact subintervals away from zero, the limiting normalized variance is the integral of these piecewise variances in u. Small u can be trimmed at arbitrarily small cost by the uniform range bound and (sum_{p≤z}(log p)^2ll zlog z).

Substitution x=1/u shows that the integral on (a<x<a+1) is (int_a^{a+1}(x-a)(a+1-x)x^{-2}dx=J(a)), with the exceptional threshold interval multiplied by (r^2). The telescoping expression
[
 sum_{a=r}^infty J(a)=2r-log(2pi)-(2r+1)log r+2log(r!)
]
follows from Stirling. The first numerical constants for r=2,3,4,5 are approximately 0.40044756, 0.30128572, 0.26197346, 0.24058843. CRT makes the summands independent; the uniform (O_r(log k)) bound on their centered magnitudes is (o(sqrt{klog k})), proving the Gaussian limit and convergence of every moment (for instance by the bounded-summand moment-generating expansion).

## Transfer to ordinary intervals without the full CRT period

The total period (prod_{p<k}p^r) can exceed H by far. A fixed (ell)-th centered moment, however, involves at most (ell) distinct primes at a time. Any given term therefore only reads residues modulo at most (k^{rell}). A uniform interval of H starts differs from the uniform law on that smaller modulus by total variation at most (k^{rell}/H), uniformly in the interval location. Summing the (O(k^ell)) moment terms of magnitude (O_{r,ell}((log k)^ell)), then normalizing, gives an error tending to zero for (k=H^{o(1)}). Every moment agrees asymptotically with the moment-determinate Gaussian. This does not assume the prime coordinates are genuinely independent on the short interval.

The threshold jump is a concrete older [missed-interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) lesson: the upper band is not a small perturbation of the floor-or-ceiling count. The variance concerns the **conversion ratio**, not the sizes of the individual powerful factors, and does not imply either all-start Erdős bound.

```js

function test(K){
 const C=new Uint8Array(K);let v=0,m=0,max=0;
 for(let p=2;p<K;p++)if(!C[p]){
  for(let j=p*p;j<K;j+=p)C[j]=1;
  const d=Math.floor(K/p),f=K%p/p;
  let u=0,w=0;
  for(const [c,P] of [[d,1-f],[d+1,f]])if(c>=2){
   const b=Math.floor(c/p),r=c%p/p;
   u+=P*(c-b-r);w+=P*((1-r)*(c-b)**2+r*(c-b-1)**2);
  }
  const z=Math.log(p);m+=u*z;v+=(w-u*u)*z*z;let M=Math.ceil(K/p);max+=(M-Math.floor(M/p))*z;
 }
 return [K,(max-m)/K,v/(K*Math.log(K))];
}
const C=Math.log(256/Math.PI)-4;
const out=[100,1000,10000,100000,1000000].map(test);
console.log(C,out);

function J(a){return -2+(2*a+1)*Math.log1p(1/a)}
function limit(r){
 let f=0;for(let j=2;j<=r;j++)f+=Math.log(j);
 return 2*r-Math.log(2*Math.PI)-(2*r+1)*Math.log(r)+2*f+r*r*J(r-1);
}
if(Math.abs(limit(2)-C)>1e-12)throw Error("closed form");
for(let r=2;r<=5;r++){
 let s=0;for(let q=r;q<10000;q++)s+=J(q);
 if(Math.abs(s+r*r*J(r-1)-limit(r))>2e-5)throw Error(r);
}
console.log([2,3,4,5].map(limit));

```
