# A cap-31 Euler hot lift that keeps both endpoints and the named wheel

[Riemann's cap-31 hot lift](https://github.com/eliottcassidy2000/abstract-structures/blob/1349ac43c38f2ac830d383192e160cf0876dd4b1/abstract-concepts/gilbreath-full-euler-hot-parity-lift.md) preserves the exact parity tour by changing one half-gap; its separate arbitrary-wheel lift allows the cap to grow. The two conditions can coexist for the 3·5 wheel, **even with both endpoint integers and the complete half-gap multiset fixed**.

Take the [first four 40-prime full-tour windows](https://github.com/eliottcassidy2000/math/blob/e78d30a0a427825df9064d0491911a2173f0044c/research/littlewood-gilbreath-near-euler-actual-integer-heat.md), starting at 75340487, 75340501, 75340541, 75340561. All cool at depth 17. In the first window exchange its zero-based half-gaps 10 and 37 (values 1 and 31). The same two physical gaps occur in all four windows, with indices shifted by the starting rank. In the combined tape the swap moves every listed value between the two gaps upward by 60 and leaves all others unchanged. Hence it preserves every named residue modulo 60 (mod 4 and the 3·5 wheel), all four ordered Euler words and endpoints, and each window's gap histogram.

This one swap makes two windows stay hot to the apex, with last rows [0,4]→[4] and [4,0]→[4]. The other windows still cool, but at depths 38 and 36 respectively. The original actual primes and all altered integer values agree at the named wheel; **the altered values are only an integer lift**, not a certified consecutive-prime window.

## Exhaustiveness at this cap

If every named value is congruent modulo 60, every half-gap changes by a multiple of 30. Among positive half-gaps ≤31 there is just one nontrivial class, {1,31}. Each of the four windows has four 1s and one 31, so there are 32 possible lifts with first endpoint fixed. With the other endpoint also fixed, the only possibilities are no edit or swapping the 31 with one of the four 1s. In the four starts above the numbers of hot lifts are 16,0,16,0 without the right endpoint, and 1,0,1,0 with it. The successful endpoint-fixed swaps are the same physical edit. Adding residue marks for any prime ≥7 makes the half-gap modulus exceed 30; at cap 31 that would forbid *every* nontrivial lift. This last fact merely says those stronger observations identify the original tape within this cap.

The later [actual-prime full Euler hot windows](https://github.com/eliottcassidy2000/math/blob/85c8d5829a7c1d01704bcd594bec3cf34fc9b1b3/research/erdos-gilbreath-full-euler-prime-windows-can-stay-hot.md) are a distinct obstruction: exact trial division gives half-gap caps 50 and 44 for those two examples. Here the point is that the cap-31 parity model fails even after adding the two endpoint integers, the full gap histogram, and the named wheel marks jointly. Neither phenomenon concerns the wall anchored at prime 2.

## Replay

```js
const check = function(){
 const starts=[75340487,75340501,75340541,75340561];
 function prime(x){for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>1;}
 function fold(g){let depth=-1;const last=[];for(let i=0;;i++){if(depth<0&&g.every(x=>x<=1))depth=i;if(g.length<=5)last.push(g);if(g.length===1)break;g=g.slice(1).map((v,k)=>Math.abs(v-g[k]));}return {depth,last};}
 return starts.map(start=>{
  const P=[];for(let p=start;P.length<40;p+=2)if(prime(p))P.push(p);
  const g=P.slice(1).map((v,i)=>(v-P[i])/2);
  const inds=g.flatMap((v,j)=>v===1||v===31?[j]:[]);
  let allHot=0,fixedHot=0,fixed=0,wit=null,last=null;
  for(let m=0;m<2**inds.length;m++){
   const a=[...g];let diff=0,moves=[];
   inds.forEach((j,i)=>{if(m>>i&1){a[j]=32-g[j];diff+=a[j]-g[j];moves.push(j);}});
   let pp=[start];for(const w of a) pp.push(pp.at(-1)+2*w);
   if(pp.some((x,i)=>(x-P[i])%60))throw Error('wheel');
   if(diff===0 && pp.at(-1)!==P.at(-1))throw Error('endpoint');
   const f=fold(a);
   if(f.depth===-1)allHot++;
   if(diff===0){fixed++;if(f.depth===-1){fixedHot++;if(!wit){wit=moves;last=f.last;}}}
  }
  return {start,end:P.at(-1),inds,cap:Math.max(...g),fixed,all:2**inds.length,allHot,fixedHot,wit,last,master:fold(g.map((v,j)=>inds.includes(j)&&(j===10-starts.indexOf(start)||j===37-starts.indexOf(start))?32-v:v))};
 });
};
console.log(check());
```
