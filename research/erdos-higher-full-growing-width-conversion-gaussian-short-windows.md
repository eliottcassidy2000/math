# The higher-full conversion factor has a Gaussian seam at growing width

For fixed \(r≥2\), let \(B_r(m)\) retain the complete prime powers in \(m\) whose exponent is at least r. The quotient of the whole-block read by the product of individual reads is
\[
 R_{k,r}(n)=\frac{B_r(\prod_{i<k}(n+i))}{\prod_{i<k}B_r(n+i)}.
\]
Center \(\log R_{k,r}\) by its exact marked-CRT mean and divide by \(\sqrt{k\log k}\). It converges to a centered normal law of variance
\[
 V_r=\sum_{a=r}^{\infty}J(a)+r^2J(r-1),\qquad J(a)=(2a+1)\log(1+1/a)-2.
\]
The same law holds for actual starts chosen uniformly in any interval of H consecutive positive integers as \(k\to\infty\), \(k=H^{o(1)}\), uniformly in the interval's location. It extends the independent [ordinary variance calculation](./erdos-powerful-block-growing-width-typical-gaussian-seam.md) and [ordinary subpower-interval transfer](./erdos-367-935-conversion-gaussian-fluctuations.md) to every fixed r.

## Local variance and its threshold layer

At p the exponent is zero if the total block valuation is below r. Otherwise it sums the individual valuations strictly below r. It vanishes for p≥k and depends only on n mod p^r. For p≤k/r the threshold is met and the exponent is \(\sum_{j=1}^{r-1}C_j-(r-1)C_r\), where C_j counts multiples of \(p^j\). Each count has range of length at most one, so the exponent's range has length at most 2(r−1). For p>k/r there are at most r hits each contributing at most r−1. These bounds control small primes and give Lindeberg.

For p/k tending to u>0, away from the breakpoints, the probability of any \(p^2\) hit is at most \(k/p^2\), negligible in the local variance. The hit count is \(\lfloor 1/u\rfloor+\operatorname{Bernoulli}(\{1/u\})\). If u<1/r the exponent is this count. If 1/r<u<1/(r−1), it is r with probability 1/u−(r−1) and zero otherwise. Above the band it is zero. The prime number theorem on compact subintervals gives the normalized variance as the integral of these piecewise variances over u; the uniform range bound and \(\sum_{p≤z}(\log p)^2\ll z\log z\) let the small-u cutoff tend to zero.

With x=1/u each interval a<x<a+1 contributes J(a), by integrating \((x-a)(a+1-x)x^{-2}\). The threshold interval carries the additional square factor r². Telescoping and Stirling give
\[
 \sum_{a=r}^{\infty}J(a)=2r-\log(2\pi)-(2r+1)\log r+2\log(r!).
\]
For r=2,3,4,5 the constants are approximately 0.40044756, 0.30128572, 0.26197346, 0.24058843. CRT gives independence and the largest centered summand is \(O_r(\log k)=o(\sqrt{k\log k})\), giving the Gaussian and convergence of all moments by the bounded-summand moment generating expansion.

## Transfer without the full CRT period

A fixed \(\ell\)-th centered moment uses at most \(\ell\) primes in each term. Its CRT modulus is at most \(k^{r\ell}\), so approximating its phase frequencies in an interval of H starts costs at most \(k^{r\ell}/H\) in total variation per term. Sum over \(O(k^\ell)\) terms, each \(O_{r,\ell}((\log k)^\ell)\) before normalization. The error tends to zero for \(k=H^{o(1)}\); Gaussian moments determine the limit. This does not make the entire sequence of local prime reads independent on that interval.

The threshold jump is a [missed-interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) effect: replacing the upper band by a floor-or-ceiling count loses the \(r^2J(r-1)\) term. This is a law for the conversion ratio, not for the individual powerful factors or an all-start Erdős bound.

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
