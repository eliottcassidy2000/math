# Error correction by the full single-flip spectral bank

Use a transitive tournament on n vertices in order, with skew sign matrix A. For j=0,…,n−1 let w_j be the all-plus observer column with just its coordinate j flipped. At observer j read the entire arc-reversal spectral difference, equivalently the list of odd moments w_jᵀ A^(2k+1) v of the unknown attachment v. Treat one observer's list as one symbol, so one corrupted symbol may change any or all of that list.

Let d_* be the smallest d≥2 for which n/d is an odd integer (d must divide n). Thus d_* is the least prime divisor for odd n≥3, and d_*=2^ν₂(n) for even n. The **exact Hamming minimum distance on real attachments modulo ker A** is
```
n − n/d_* − 1.
```
For odd **prime** n the distance n−2 is also exact on binary sign attachments with any one specified anchor bit. For odd n divisible by 3 the distance 2n/3−1 is exact on binary attachments with the first bit specified. These are statements about the full odd-moment differences, not the first-moment-only compressed bank or the two full characteristic polynomials.

## A line meets the phase circle at most twice

For ζ^n=−1 the geometric vector (1,ζ,…,ζ^(n−1)) gives the eigenvalue λ=(1+ζ)/(1−ζ), as in [the two-observer construction](lagrange_rule30_physical_spectral_observer_bank_20261211.md). Discard ζ=−1 if present (the kernel). Each remaining real eigenplane is isolated by Vandermonde interpolation on λ² using the odd moments. Within a plane the observer's complex readout, up to conjugation and a common nonzero factor, is
```
g_j = 1 − (1−ζ)ζ^j.
```
Indeed its unnormalized value is 2/(1−ζ)−2ζ^j. Suppose two attachments differ nontrivially on this plane. Equality of their odd readouts at j requires that g_j lie on a specific real line through the origin: this is a single nonzero real linear equation on the phase projection, since A acts invertibly on the plane. The points 1−(1−ζ)ζ^j lie on a circle, so at most two distinct phases can meet that line, including when one is zero.

Write the order of ζ as 2d. Since ζ^n=−1, n/d is odd. Among the n consecutive indices, each phase occurs at most (n/d+1)/2 times. Hence there are at most n/d+1 colliding observers, and no more than n/d_*+1 for a difference supported on *any* set of planes. This proves the real distance lower bound. It is sharp: choose a difference supported on a d_* plane along the physical projection of w_0, and g_0=ζ, g_1=ζ(ζ+ζ^(-1)−1) lie on the same real line. The phases j=0 and j=1 each hit their maximum multiplicity (n/d_*+1)/2. Odd skew powers have zero bilinear form on a one-dimensional real line within that plane. This gives exactly the required number of identical replies.

## Binary witnesses and smaller banks

For odd n, the transitive kernel vector k_i=(−1)^i is a sign vector. The two real projected observers w_0 and w_1 lie along the same line on *every* eigenplane by the displayed identity. Consequently δ=w_0±k, with the sign chosen to make δ zero at the specified anchor, is a nonkernel difference of two binary sign vectors giving identical replies to observers 0 and 1. Every entry of δ is 0 or ±2, so choose the two sign vectors coordinatewise, with any specified common anchor value. For prime n this achieves the lower bound.

If 3 divides odd n, take instead a difference proportional to the repeating sequence (0,0,1,0,0,−1). This sequence is
```
(2/3)[cos(π(i−2)/3) + (−1)^i/2].
```
Its off-kernel part lies entirely in the order-six plane. At ζ=e^(iπ/3), the conjugate Fourier coefficient of w_0 has phase ζ^(-2), so that cosine is in the required direction. The first component of the sequence is zero, and twice the sequence is a difference of sign vectors with any common first bit. It attains the same multiplicity bound as the real witness. No exact binary minimum is asserted here for other composite orders.

For a shorter bank, take the first M consecutive single-coordinate flips, where M≤min(n,2d_*). Every active plane then has distinct phases across the chosen indices, so at most two observer symbols can collide. In particular M=2t+3 suffices to correct t corrupted observer symbols if that many fit. The bound follows from distance ≥2t+1, by nearest-word decoding. At prime size the full bank corrects floor((n−3)/2) corruptions even when an adversary knows the attachment. The anchor is taken as fixed, not as one of the noisy replies.

## Exact replay

This compares the minimum distances of whole banks at n=3,5,7,9,11 over a finite prime field, with the first bit fixed, and verifies the periodic witness through n=33. Modular comparison can only create additional collisions, so these checks do not assume floating phase equality. The phase-circle argument proves the all-size result.
```javascript
const P=1000003,mod=x=>(x%P+P)%P;
function bank(n){
 const T=v=>v.map((_,i)=>mod(v.slice(i+1).reduce((a,b)=>a+b,0)-v.slice(0,i).reduce((a,b)=>a+b,0)));
 return Array.from({length:n},(_,j)=>{
  let v=T(Array.from({length:n},(_,i)=>i===j?-1:1));
  const E=[];for(let k=0;k<(n-1)/2;k++){E.push(v);v=T(T(v));}return E;
 });
}
const sig=(B,v)=>B.map(rows=>rows.map(r=>mod(r.reduce((a,x,i)=>a+x*v[i],0))).join(","));
const dist=(s,t)=>s.reduce((a,x,i)=>a+(x!==t[i]),0);
for(const n of [3,5,7,9,11]){
 const B=bank(n),S=Array.from({length:1<<(n-1)},(_,z)=>sig(B,Array.from({length:n},(_,i)=>i&&z>>(i-1)&1?-1:1)));
 let m=n;for(let i=0;i<S.length;i++)for(let j=0;j<i;j++)m=Math.min(m,dist(S[i],S[j]));
 if(m!==(n===9?5:n-2))throw Error([n,m]);console.log([n,m]);
}
for(const n of [3,9,15,21,27,33]){
 const B=bank(n),v=Array.from({length:n},(_,i)=>[0,0,1,0,0,-1][i%6]);
 if(dist(sig(B,v),sig(B,v.map(()=>0)))!==n-n/3-1)throw Error(n);
}
```

* [The totient law for a reference and one flip](https://github.com/eliottcassidy2000/math/commit/cb841491bf0603b0315064e43aea9378d15c25c9) counts broken eigenplanes of a single two-observer pair. The full flip bank instead reads the root-of-unity **order** as its worst possible collision multiplicity.
* [Robust first-moment observers](https://github.com/eliottcassidy2000/math/commit/52b17a231335585986f9c8be25b93398b3bd02ad) count corrupted scalar replies in general parents. Here each symbol contains all odd moments, so the two corruption radii are not interchangeable.
* [Last-disagreement readout geometry](https://app.slack.com/archives/C0CR5PHT4LR/p1796967143017839) distinguishes response Hamming length from numerical height. The distance here likewise counts physical observer symbols rather than the size of a coefficient in the spectrum.
