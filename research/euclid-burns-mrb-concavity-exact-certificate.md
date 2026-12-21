# An exact interval proof of Burns's word-complexity concavity conjecture

[Marvin Ray Burns's statement](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM) defines (C(a)=\sum_{n\ge1}(-1)^n((1+a(n-1))^{1/n}-1)) for (a\ge1) and conjectures (C''(a)<0) on that domain. **This holds on the full stated half-line.** The proof is analytic on the infinite tail and uses an exact integer interval certificate on a compact interval. It does not assert concavity on the extension toward zero: [Erdős's endpoint analysis](https://github.com/eliottcassidy2000/math/blob/b27205538e13496da7f15f6073a6204ef75231a1/research/erdos-mrb-burns-family-smooth-nonanalytic-corner.md) gives strict convexity near zero.

Burns's [Geometry](https://marvinrayburns.com/ThegeometryV11.pdf) interprets the undeformed terms as cube edges, and his [Lebsir regrouping](https://www.academia.edu/180816586/What_Lebsirs_Prime_Progressions_Gave_the_MRB_Problem_Square_Interval_Symmetry_Pronic_Centers_and_Euler_Polynomial_Corrections) retains the even/odd signs while changing alignments. This proof likewise retains the sign and uses a one-sided tail, but differentiates in Burns's parameter rather than taking deep index differences as in the [bulk Newton sign analysis](https://github.com/eliottcassidy2000/math/blob/0275f024efc1a19c972bc99be411455a6fae5deb/research/weil-mrb-bulk-newton-sign-chambers-and-square-blocks.md).

Define (h(x,a)=(x-1)^3 x^{-2}(1+a(x-1))^{-2+1/x}). Then (C''(a)=\sum_{n\ge2}(-1)^{n+1}h(n,a)). The paired series can be differentiated twice locally uniformly on (a>0): for the summands before pairing, each of the first three (x)-derivatives needed here (one index derivative of each parameter order 0, 1, 2) is (O_K((1+\log x)/x^2)) on a compact positive parameter interval (K). This follows from the product rule and (1+a(x-1)\asymp_K x); for parameter order zero apply it to the exponential of (log(1+a(x-1))/x). Thus the even-odd differences are normally summable and give the stated second derivative.

For (a\ge1) and real (x\ge4), logarithmic differentiation in (x) gives
```
∂x log h = 3/(x−1) − 2/x − log(1+a(x−1))/x²
           − (2−1/x) a/(1+a(x−1)).
```
Use (a/(1+a(x-1))\ge1/x) and (1+a(x-1)\ge x). Multiplying the bound by (x^2) leaves (-x+4+3/(x-1)-\log x<0) for (x\ge4): the rational part is at most 1 and is decreasing there. The sequence tends to zero, so every odd truncation at (N\ge3) is an upper bound for (C''). In particular (C''\le-h(2,a)+h(3,a)). The ratio of these two positive terms is ((32/9)(1+a)^{3/2}/(1+2a)^{5/3}), strictly decreasing. At (a=5) its sixth power is less than 1 by the integer check (32^6 6^9 <9^6 11^{10}). This settles (a\ge5).

On ([1,5]) use (N=41) and the intervals ([j/256,(j+1)/256]). Each (h(n,a)) decreases in (a); bound odd terms at the left endpoint from above and even terms at the right endpoint from below. The greatest resulting upper bound on the odd truncation is (-1699089/10^9<0). Here is the full replay, with no floating point powers and no numerical assumption: at (a=j/D) write (v=D+j(n-1)) and bound ((v/D)^{1/n}) between successive multiples of (1/S) by comparing (D t^n) to (S^n v). Multiply by the exact rational factor ((n-1)^3D^2/(n^2v^2)) and round outward once more.

```js
const certify = (D=256,N=41)=>{const d=BigInt(D), S=1000000000n;function bounds(j,n){const k=BigInt(n),m=k-1n, a=d+BigInt(j)*m; const target=S**k*a;let lo=S,hi=2n*S;while(hi**k*d<=target)hi*=2n;while(hi-lo>1n){let t=(lo+hi)>>1n;if(t**k*d<=target)lo=t;else hi=t;}const den=k*k*a*a,num=m*m*m*d*d;return [num*lo/den,(num*hi+den-1n)/den];}let prev=Array.from({length:N+1},(_,n)=>n<2?null:bounds(D,n));let max=-S,where=0;for(let j=D;j<5*D;j++){let next=Array.from({length:N+1},(_,n)=>n<2?null:bounds(j+1,n));let upper=0n;for(let n=2;n<=N;n++)upper+=n%2?prev[n][1]:-next[n][0];if(upper>max){max=upper;where=j;}prev=next;}return [max,where,(32n**6n*6n**9n<9n**6n*11n**10n)];};
const [upper,where,tail]=certify();
if (upper !== -1699089n || where!==256 || !tail) throw Error("certificate failure");
```

This is a computer-assisted proof of the sign, not a plot or a large finite sample of parameter values. The partition covers every real parameter in the compact interval, and the analytic comparison covers the rest. No scope is claimed for other word-complexity families or for the MRB constant's arithmetic nature.
