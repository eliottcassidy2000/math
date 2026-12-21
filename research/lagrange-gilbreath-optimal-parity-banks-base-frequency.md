# Exactly which minimum parity-order banks require a base report

**PROVED in the linear parity model.** Take \(N+1\) points with fixed endpoints. Use [Littlewood's middle-seam test](https://github.com/eliottcassidy2000/math/blob/8fb1c9cdbc3107f80f27b1ce668c96e388d8f08a/research/littlewood-gilbreath-full-order-bank-middle-seam.md) and [Cauchy's classification of all minimum banks](https://github.com/eliottcassidy2000/math/blob/6635a41bda5131a4bd589cdaca04d187f9fb9acf/research/cauchy-gilbreath-all-minimum-positive-omission-order-banks.md). An order determines its full swap space as well as a base report. Here “requires a base” means that swaps alone are insufficient even though the chosen minimum bank recovers full relative interior parity.

For even \(N\) no minimum bank needs a base. For odd \(N=B+R\), with \(B\) the highest power of two in \(N\) and \(b=(N-1)/2\), only the final order \(m\) can settle the middle edge. It needs a base exactly when **\(m\ge b\) and \(N-m\) is a power of two**. Every earlier band choice is unrestricted by this condition.

* If \(N\) is not Mersenne, the number of these final orders is \(\log_2 B-\lceil\log_2(B-R)\rceil\), out of \(R\) choices.
* At \(N=2B-1\), it is \(1+\log_2 B\), out of \(B\) choices.
* Multiply either count by the product of cardinalities of the earlier choice intervals to count actual banks. At \(N=127\), exactly **68,355 of 624,960** banks need a base; at \(N=173\), none of the 2,925 do.

## Why only the final order matters

Earlier optimal orders satisfy \(m<R+1\). For the central edge \(b\), the submask witness \(s\) would have to satisfy \(s\le b<B\), hence \(s\le R-m\) from the low part of \(N-m\); its lower bound is \(b-m+1>R-m\). An earlier order therefore cannot supply the swap. Any optimal final order \(m<b\) supplies it: the contiguous-strip proof in the all-bank classification applies at this edge because \(b-m+1\ge1\) absorbs the extra central lower bound. For \(m\ge b\) the interval is exactly \([1,N-m-1]\), so the edge is missing precisely when \(N-m\) has no nonzero proper submask, i.e. is a power of two. The crossing-base formula is one there. For odd non-Mersenne \(N\) the eligible powers lie in \([B-R,b+1]\), and \(B/2\le b+1<B\); at Mersenne width they run from 1 through \(B\).

## Dyadic-shell frequency

Choose an odd \(N\) uniformly from \([B,2B)\), then choose one of its minimum banks uniformly. The probability it requires a base is
\[
\frac{C+o(1)}{B},\qquad
C=\sum_{j\ge1}-\log(1-2^{-j})=1.2420620948\ldots.
\]
Indeed, away from the last odd width the final-order fraction equals \(R^{-1}\sum_{j\ge1}\mathbf1\{R/B\ge1-2^{-j}\}\). For a fixed \(j\), multiplying its average by \(B\) gives the Riemann sum for \(\int_{1-2^{-j}}^1dx/x\). The tails are bounded by \(O(2^{-J}+(\log B)/B)\) after term \(J\), since \(B/R\le2\) on those intervals and each grid count differs from its interval length by at most one. The last odd width contributes \(O((\log B)/B)\) to this scaled average. Precisely half the odd widths in a shell have *some* optimum bank needing the base (\(R>B/2\)), but a uniformly picked optimum bank rarely needs one. This is a different statement from sampling uniformly across all banks of all widths.

## Replay

Here are direct interval-mask checks through \(N=320\). They confirm that no earlier band swaps the middle edge and test every eligible final order.

```js
function edge(N,m,i){const S=N-m,l=Math.max(0,i-m+1,2*i+2-N),u=Math.min(S,i,2*i-m);
 for(let s=l;s<=u;s++)if(!(s&~S))return true;return false;}
function mask(N,m,base=true){let x=0n;for(let i=1;i<=N-2;i++)if(edge(N,m,i))x|=1n<<BigInt(i);let b=N>>1;if(base&&N%2&&(m>=b||!(b&(b-m))))x|=1n<<BigInt(b);return x;}
function info(N){
 let P=[];for(let B=2;B<=N;B*=2)if(N&B){let m=N%B+1;P.push({B,m,c:mask(N,m,false),V:[],p:0n});}
 const U=(1n<<BigInt(N-1))-2n;
 P.forEach(z=>{z.p=z.c&~P.reduce((h,w)=>w===z?h:h|w.c,0n);if(N%2)z.p&=~(1n<<BigInt(N>>1));if((N&(N+1))===0&&z===P.at(-1))z.p|=1n<<BigInt(N>>1);});
 for(let m=1;m<N;m++){
   let B=2**Math.floor(Math.log2(N^(N-m))), z=((N&(N+1))===0&&m>=N>>1)?P.at(-1):P.find(x=>x.B===B)??P[0],v=mask(N,m);
if((v&z.p)===z.p)z.V.push([m,v]);
 }
 let core=P.reduce((h,z)=>h|z.V.reduce((s,V)=>s&V[1],U),0n);
 return {N,P,U,core,factor:U===core};
}

let n=0,examples=[];for(let N=4;N<=320;N++){let z=info(N),b=N>>1,B=z.P.at(-1).B,R=N%B,F=z.P.at(-1).V.map(([m])=>m),req=[];
if(N%2){for(let q of z.P.slice(0,-1))if(q.V.some(([m])=>edge(N,m,b)))throw Error("earlier center");
let D=F.filter(m=>!edge(N,m,b)),E=F.filter(m=>m>=b&&((N-m)&(N-m-1))===0);
if(D.join()!==E.join())throw Error("center");
let T=(N&(N+1))===0?1+Math.log2(B):Math.log2(B)-Math.ceil(Math.log2(B-R));if(T!==D.length)throw Error("count");req=D;
}n+=F.length;
if([119,127,173,253,255,317].includes(N)){let P=z.P.slice(0,-1).reduce((a,b)=>a*BigInt(b.V.length),1n);examples.push([N,req,(P*BigInt(req.length)).toString(),(P*BigInt(F.length)).toString()]);}}
console.log({n,examples,C:[...Array(60)].reduce((x,_,j)=>x-Math.log1p(-(2**(-j-1))),0)});
```
