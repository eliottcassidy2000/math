# One boundary sign forces a half-width response, not just four sources

Set P=2^d≥16, H=P/2, Q=P/4, and put the single negative reference at (3Q−2,0), one layer before the [blind seam](https://github.com/eliottcassidy2000/math/blob/4d1e3ca8e8c082604d03936d3f862c49e98e83cd/research/gilbreath-boundary-sign-two-pool-and-top-bit-seams.md). Let T be the set consisting of H and every interior source of Hamming weight d−1.

**Theorem.** Among all mod-four-invisible gates, exactly one activated response is odd on T: (H−1,Q). Its mask is the full interval [Q,3Q−1], with H sources. Thus no menu restricted to smaller support, or omitting that single gate regardless of menu size, can control the full even interior. The obstruction and the unique crossing hold at every dyadic width. Rank replay through 1024 gives P−4 without it at support cap H/2, and P−3 with it at cap H. We do not assert the latter rank equality at arbitrary width.

## Proof by parity decimation

For gate (u,i), write N=P−1−u. Its activation bit is the one-carry indicator for binom(N,i), XOR the reference's Lucas bit i ⊆ v−u with v=3Q−2 and u<v. Compare its parity mask z^i(1+z)^u against T. At width H the decimated even part of T is {Q,H−1}; its odd part is the entire slice of weight d−2. The two parts occupy the same half-width index space. The following four cases use the [one-carry slice law](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md) and the known [blind seam](https://github.com/eliottcassidy2000/math/blob/4d1e3ca8e8c082604d03936d3f862c49e98e83cd/research/gilbreath-boundary-sign-two-pool-and-top-bit-seams.md).
 
1. **u even, i even.** The even copy is the gate (u/2,i/2) at width H under reference (3H/4−1,0); both the carry count and the sign test reduce exactly. This is the blind reference there, so Q is unreadable, and H−1 is an outer endpoint. Thus neither contributes.
2. **u even, i odd.** Only odd indices occur, and the reference Lucas bit is zero: v−u is even. The gate is the positive half-width gate after decimation and preserves the specified Hamming slice.
3. **u=2w+1, i=2r.** Both parity pieces have mask z^r(1+z)^w. The effective test set is the XOR of the two decimated sets, which, ignoring the endpoint H−1, is precisely the smaller version of T. Also v₂ binom(2(H−1−w),2r) = v₂ binom(H−1−w,r). The reference test reduces to r ⊆ 3H/4−2−w, strictly below that reference (equality could only contribute at r=0, which is not an interior invisible gate). This is the same problem at width H, so the unique exceptional smaller gate (Q−1,Q/2) lifts to (H−1,Q).
4. **u=2w+1, i=2r+1.** The odd piece is z^r(1+z)^w and the even piece is its shift by one. Pulling back {Q,H−1} therefore cancels Q−1 and H−2 from the odd test set. The remaining points are H−1−2^k, 1≤k≤d−3, all odd. Put M=H−1−w. The carry count is 1+v₂(M)+v₂ binom(M−1,r), by the identity for binom(2M,2r+1). If w is even, only r odd can hit the remaining points; M−1 is even, so the one-carry bit vanishes by Lucas. The reference bit vanishes too because 3H/4−2−w is even. If w is odd the one-carry bit always vanishes. Write w=2b+1. After restricting to odd indices again, the smaller mask is z^floor(r/2)(1+z)^b. If the reference bit is one, c=floor(r/2) is a submask of 3Q/4−2−b. Its mask then ends at c+b≤3Q/4−2; the smallest remaining test point after this second decimation is 3Q/4−1. There is no hit.

The base P=16 is obtained directly from the activation formula (replay below). The sole surviving gate has mask z^Q(1+z)^(H−1), the whole interval [Q,3Q−1]. It hits T in exactly H−1, H and 3Q−1, an odd count. The [simultaneous edit theorem](https://github.com/eliottcassidy2000/math/blob/e251e8d547bd67fb7680d6752b75ed6d7c4bef98/research/gilbreath-simultaneous-invisible-toggles-mod-eight.md) makes its presence necessary even in an edit subset containing many other gates. This concerns frozen sign transport, not a certificate from consecutive primes.

## Exact rank and unique-gate replay

```js
function annih(P,v,j,lim){const pc=x=>{let n=0;while(x){n++;x&=x-1;}return n;};let B=Array(P).fill(0n),r=0,W=[],hit=[];
for(let u=1;u<P-1;u++){if(pc(u)>lim)continue;let n=P-1-u,base=0n;for(let i=0;i<=u;i++)if((i&u)===i)base|=1n<<BigInt(i);
for(let i=1;i<n;i++){let k=pc(i)+pc(n-i)-pc(n),t=i-j,h=v-u,flip=h>0&&t>=0&&(h&t)===t;if(!k||((k===1)===flip))continue;let x=base<<BigInt(i);
while(x){let c=x.toString(2).length-1;if(B[c])x^=B[c];else{B[c]=x;r++;W.push([u,i]);break;}}}}
const check=(x,y)=>{let z=x&y,t=0;while(z){t^=1;z&=z-1n;}return t;};
for(let f=1;f<P-1;f++)if(!B[f]){let x=1n<<BigInt(f);for(let i=f+1;i<P-1;i++)if(B[i]&&check(x,B[i]))x|=1n<<BigInt(i);hit.push(Array.from({length:P-2},(_,i)=>i+1).filter(i=>x>>BigInt(i)&1n));}
return {r,W:W.slice(-12),hit};}
for(const P of [16,32,64,128,256,512,1024]){
 const d=Math.log2(P),H=P/2,Q=P/4,v=3*Q-2;
 const a=annih(P,v,0,d-2),b=annih(P,v,0,d-1);
 if(a.r!==P-4||b.r!==P-3)throw Error("rank");
 const pc=n=>{let r=0;for(;n;n&=n-1)r++;return r;};
 const T=[H,...Array.from({length:d},(_,k)=>P-1-2**k)];
 const good=[];
 for(let u=1;u<P-1;u++)for(let i=1;i<P-1-u;i++){
  const n=P-1-u,k=pc(i)+pc(n-i)-pc(n),t=v-u;
  if(k===0||((k===1)===(t>0&&(i&t)===i)))continue;
  if(T.filter(x=>x>=i&&((x-i)&u)===x-i).length%2)good.push([u,i]);
 }
 if(JSON.stringify(good)!==JSON.stringify([[H-1,Q]]))throw Error("unique gate");
 console.log(P,a.r,b.r,good);
}
```
