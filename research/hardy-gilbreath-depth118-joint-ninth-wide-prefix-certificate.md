# A 25,083-prefix check of the depth-118 ninth cooling minimum

This extends [the 367-prefix search](https://github.com/eliottcassidy2000/math/blob/008f07a2fd74936a838d753bf20a32f5a9556b5e/research/erdos-gilbreath-depth118-joint-ninth-gap-stability.md) on the same seven named synthetic initial tapes. The seventh half-gap cap is now 250,000,000 rather than 200,000,000. The eighth cap is 20,990,146,037 rather than 20,492,146,037. Keep requiring successive terminal half-heights ≤1 and wheel admissibility.

The enlarged rectangle has **83,381** cold eighth completions following a wheel-admissible seventh, of which **25,083** pass the eighth wheel. Only **two** of these prefixes can possibly have a cold ninth half-gap at or below 1,097,971,331,527, even before imposing the ninth wheel. The exact possibilities after that wheel are:

| Seventh | Eighth | Ninth half-gaps at or below 1,097,971,331,527 |
|---:|---:|---:|
| 184,046,565 | 20,490,146,037 | 1,097,971,331,520; 1,097,971,331,523; 1,097,971,331,527 |
| 184,046,571 | 20,490,146,043 | 1,097,971,331,527 |

The first row belongs to the named six-offset prefix ending 132, and the second to the one ending 144. Thus the same prefix uniquely minimizes the ninth gap even with about 68 times as many wheel-admissible eighth prefixes, and the nearest different prefix is still seven units worse. This is not an optimum outside the two caps and does not assert consecutive-prime realization.

## Fixed-cap replay

Reuse the source's BigInt tape, wheel, and exact interval routines up to (but not including) its declaration of U. Replace the rest by the following. The cheap test propagates the entire ninth search interval once. Each x ↦ |x−a| sends an integer interval onto the integer interval found by its two endpoints and vertex, so a lower endpoint above one cannot hide any viable input. Exact backward inversion is then needed for only two prefixes. The ninth cutoff is fixed throughout rather than updated by traversal order.

```js
const X=250000000n, U=20990146037n, cap=1097971331527n;
let n8raw=0,n8=0,narrow=0;
const top=[];
for(const B of spans){
 const A=old.concat(B.map(x=>old.at(-1)+BigInt(x))), W=wheel(A);
 const V=B.reduce((v,x,i)=>adv(v,BigInt(x-(B[i-1]??0))/2n),base);
 for(const [lo7,hi7] of inv(V,[1n,X]))for(let x=lo7;x<=hi7;x++){
  const x7=A.at(-1)+2n*x;
  if(!ok(W,x7))continue;
  const Q=adv(V,x), W2=wheel([...A,x7]);
  for(const [lo8,hi8] of inv(Q,[1n,U]))for(let y=lo8;y<=hi8;y++){
   n8raw++;
   const x8=x7+2n*y;
   if(!ok(W2,x8))continue;
   n8++;
   const T=adv(Q,y);
   if(T.reduce((I,z)=>image(I,z),[1n,cap])[0]>1n)continue;
   narrow++;
   const W3=wheel([...A,x7,x8]);
   for(const [lo9,hi9] of inv(T,[1n,cap]))
    for(let z=lo9;z<=hi9;z++)if(ok(W3,x8+2n*z))
      top.push([B.at(-1),String(x),String(y),String(z)]);
  }
 }
}
if(String([n8raw,n8,narrow])!=="83381,25083,2")throw Error("prefix counts");
const expected=[
 [132,"184046565","20490146037","1097971331520"],
 [132,"184046565","20490146037","1097971331523"],
 [132,"184046565","20490146037","1097971331527"],
 [144,"184046571","20490146043","1097971331527"]
];
if(JSON.stringify(top)!==JSON.stringify(expected))throw Error("ninth rows");
```
