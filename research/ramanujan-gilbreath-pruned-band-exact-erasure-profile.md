# The exact whole-band erasure profile of the carry-safe cube bank

The [unique thinning](https://github.com/eliottcassidy2000/math/blob/e322bae8ce98be514147c6b6f288a547a52bc164/research/weil-gilbreath-pruned-high-band-bank-rank-and-unique-thinning.md) from 40 to 30 bands keeps the same joint zero constraints at 769 scans. It does **not** keep the same rank after erasures. At width 256, erasing 20 arbitrary bands leaves worst-case ranks **12,032** for the full 40-band bank and **8,960** for its unique 30-band thinning. Here erasure deletes all reports of a named band; this is not a raw gap-bit error or a prime-driver count.

## Decompose the supports into independent interval components

Use the safe-bank notation of the cited proof, with high width q bits, degree k, safety horizon L=2^b, and every residue lane of length L. Put B=binom(q−b−1,k−1) and A=binom(q−b,k). In each lane, a named band is exactly the coordinate subspace of its length-L exponent interval in the common shifted Pascal basis.

* There are A−B isolated intervals, from even high blocks of weight k.
* There are B independent paired components. Each starts with an even high block of weight k−1, and its successor is an odd high block of weight k. In coordinates starting at the even block, the interval starts are 1,2,4,…,L/2,L. Every odd weight-k block arises in exactly one such pair. The entire exponent union of a pair is {1,…,2L−1}.
    
Different components have disjoint exponent sets. The 30-style thinning retains each isolated interval, and just starts 1 and L in each paired component.

## Complete worst-case profile

In one full pair let e be the number of erased bands. For e≤b, the surviving intervals' union is a single interval with length L plus the range between surviving starts. The range for b+1−e starts is minimized by the first b+1−e starts because their spacings increase. The maximum loss relative to 2L−1 is therefore
     
     f(e)=L−L/2^e        for 0≤e≤b,
     f(b+1)=2L−1.

For a thinned pair use f(0)=0, f(1)=L−1, f(2)=2L−1. In both cases an isolated interval loses L when erased. Every increment of either pair curve is at most L, so taking isolated erasures first always attains a maximum: exchange a pair erasure out if an isolated interval remains. Let R be the unused erasure budget afterward. Among pairs, enumerate c fully erased components. If n=B−c pairs remain after charging for those c, distribute the remaining erasures as evenly as possible across the n pairs: the increments of the full-pair curve prior to its final jump decrease, and in a thinned nonfull pair each count is just zero or one. An exchange from a larger count to a smaller one proves the equalized maximum. Take the best feasible c. This gives the exact worst joint rank after every number of erasures; all lanes have the same lost exponent count, so multiply by the number of lanes. Erasing a mandatory isolated band can already lose rank, so the extra ten bands are not an erasure-correcting bank for **every** full-rank query.

In the named example L=4, P=256 and A=20,B=10. The starting rank is 256·110=28,160. With 20 erasures, first erase ten isolated intervals. In the full bank the remaining ten erase three entire pairs and one band in another, losing 40+3·7+2=63 exponents per lane. In the thinned bank the remaining ten erase five whole pairs, losing 40+5·7=75. Thus the optional bands protect 3,072 dimensions in this worst-case comparison. This applies to the joint zero-test span, not to the per-band finite prime census.

Archive contrast: [generalized Pascal audit weights](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-pascal-audit-generalized-weights.md) minimize named raw-site support for invisible code spaces. Here we maximize lost rank under removal of whole *measurement groups*, using interval components. The two erasure metrics are not interchangeable.

## Replay

The code exhausts interval erasures inside each local component through b=8 and checks 27,144 global allocations against independent convolution.

```js
function C(n,k){if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return v}
function pc(x){let n=0;for(;x;x&=x-1)n++;return n}
let checks=0;
for(let b=1;b<=8;b++){
 const L=2**b,S=Array.from({length:b+1},(_,i)=>2**i),f=e=>e===b+1?2*L-1:L-L/2**e;
 for(let e=0;e<=b+1;e++){
  let best=-1;
  for(let m=0;m<1<<S.length;m++)if(pc(m)===e){
   let U=new Set;for(let i=0;i<S.length;i++)if(!(m>>i&1))for(let j=0;j<L;j++)U.add(S[i]+j);
   best=Math.max(best,2*L-1-U.size);
  }
  if(best!==f(e))throw Error('block');
 }
 for(let A=0;A<=12;A++)for(let B=0;B<=8;B++){
  let D=[0];
  for(let j=0;j<A+B;j++){
   let U=[],r=j<A?1:b+1;
   for(let i=0;i<D.length;i++)for(let e=0;e<=r;e++)U[i+e]=Math.max(U[i+e]??-Infinity,D[i]+(r===1?e*L:f(e)));
   D=U;
  }
  for(let e=0;e<D.length;e++){
   let x=Math.min(e,A),R=e-x,best=-Infinity;
   for(let c=0;c<=B;c++){
    let n=B-c,w=R-c*(b+1);
    if(w<0||w>n*b)continue;
    if(!n){best=Math.max(best,c*f(b+1));continue}
    let q=Math.floor(w/n),s=w-q*n;
    best=Math.max(best,c*f(b+1)+(n-s)*f(q)+(s?s*f(q+1):0));
   }
   if(D[e]!==x*L+best)throw Error('allocation');checks++;
  }
 }
}
console.log({checks,A:C(6,3)-C(5,2),B:C(5,2)});
```
