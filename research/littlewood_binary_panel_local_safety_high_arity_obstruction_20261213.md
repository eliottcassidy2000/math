# Binary panel safety has an arbitrarily high-arity obstruction

The [two-panel affine-support criterion](https://github.com/eliottcassidy2000/math/commit/e2871b2eb513e98a968ea4a49ab0409d4f914135) and [registration counts](https://github.com/eliottcassidy2000/math/commit/c423419b9125f1afb4f96629138f2876b159bf61) suggest checking small collections of panels on a common bank. This does not certify a whole multiway contraction, even if **every proper subcollection** is safe.

Take r≥2 named balanced binary reads on a uniform bank of N=2^d addresses. Each read can be the first output bit of its own address permutation. Call a subcollection safe when all normalized products of the selected signs have integer averages. Equivalently its joint read is uniform on an affine subspace. (Scope: multiple registered reads of one address, not just contraction of two given panels.)

**Classification.** If every proper subcollection is safe but the complete set is unsafe, every proper subcollection is in fact jointly independent. All the nonconstant Fourier coefficients vanish except the full r-way parity coefficient ρ. For d≥r, put K=2^(d−r). The number of addresses for each output word y is
```
K + t·(−1)^(y_1+...+y_r),      ρ=t/K,      −K<t<K,   t≠0,   t integer.
```
Every such value occurs. In particular d=r+1 is the first address rank at which the obstruction is possible. The maximal binary precision loss is exactly d−r bits when d≥r+1. For three reads, sixteen addresses are enough and eight cannot suffice when every pair is safe.

## Why a proper relation makes the whole read safe

For a sign product, integrality means the average is 0 or ±1. The ±1 coefficients are precisely the deterministic parity relations. They form a subspace of characters with a compatible sign on it. If all other coefficients vanish, Fourier inversion gives the uniform law on the corresponding affine coset. This also proves the converse.

If there is a nontrivial relation on a proper subcollection, solve it for one participating bit. The full joint law is then the graph of an affine function over the law of the other r−1 reads, which is already uniform on an affine coset. That makes the full law safe. Hence any minimal failure has no proper relation. On every proper subset all its nonconstant Fourier coefficients must then be zero, giving the independence and the claimed distribution by Fourier inversion. If d<r−1 such independence is impossible by the support size of the (r−1)-read. If d=r−1 the two parity cell counts are nonnegative integers summing to 1, so ρ=±1 and the full read is safe. If d=r the possible coefficients are −1,0,1, also safe.

## Construction using just one nonlinear registration

On input (x_1,…,x_(r−1),u), with u a vector of d−r+1 hidden bits, keep the first r−1 reads as x_i, and use
```
y_r = x_1+...+x_(r−1)+b(u)  (mod 2).
```
Here b is any Boolean function. This last read comes from the first output bit of an invertible registration: replace x_1 with y_r and preserve all other coordinates. The full parity is b(u), while any proper subset of reads is balanced and independent by eliminating a missing x_i or ignoring y_r. Choosing the number of hidden addresses with b=1 realizes any t above. In particular using just two hidden bits and b(u,v)=uv gives ρ=1/2, an exact one-bit loss seen only by the full contraction. The maximum loss uses t odd. No bounded arity of safety check can detect every obstruction as the number of incident reads grows.

## Exact enumeration, and what happens with many hidden addresses

For each unsafe t, the number of ordered lists of read functions on the labeled address bank is exactly
```
W(t) = N! / [ (K+t)!^(2^(r−1)) · (K−t)!^(2^(r−1)) ].
```
To count ordered lists of separate realizing permutations instead, multiply by ((N/2)!)^(2r): every balanced read allows separate bijections on its two output fibers. The formula counts read lists, not lists satisfying a constraint on how many realizing permutations are shared.

For fixed r and d growing, among independently uniform balanced reads **conditioned on every proper subcollection being safe**, the chance the full collection is safe is asymptotic to
```
sqrt(2^(r−1)/(πK)) = 2^(r−1/2) / sqrt(πN).
```
Indeed any profile with a proper deterministic relation lives in one of finitely many hyperplanes of size 2^(r−1) and gives only O_r((2^(r−1))^N) read lists, exponentially smaller than W(0) by Stirling. Without proper relations the exact denominator is Σ_(t=−K)^K W(t), and the safe cases are t=0 and t=±K. The extremes are exponentially negligible. To compute the sum, set M=2^(r−1). For t≥0,
```
W(t)/W(0) = [∏_(j=1)^t (K−j+1)/(K+j)]^M .
```
Uniformly for |t|≤K^(3/5) its log is −Mt²/K + O_r((|t|+1)^3/K²). Outside that range the bound exp(−Mt²/(2K)) follows termwise from log(1−z)≤−z. The Gaussian Riemann sum is asymptotic to sqrt(πK/M). Thus, in this sampling model, conditioning on all proper safety checks makes a *missed* high-arity defect generic, not exceptional.

## Replay for the smallest-bank family

```js
for(let r=2;r<=10;r++){
 const s=2,N=2**(r-1+s),count=new Int32Array(2**r);
 for(let a=0;a<N;a++){
   const x=a&((1<<(r-1))-1),h=a>>(r-1);
   let parity=0; for(let v=x;v;v>>=1)parity^=v&1;
   const y=parity^+(h===3);
   count[x|(y<<(r-1))]++;
 }
 for(let m=0;m<2**r;m++){
   let z=0;
   for(let y=0;y<count.length;y++){
     let sign=1;for(let v=m&y;v;v&=v-1)sign=-sign;
     z+=sign*count[y];
   }
   const expected=m===0?N:m===(1<<r)-1?N/2:0;
   if(z!==expected)throw Error("moment mismatch");
 }
}
```
