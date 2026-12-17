# Optimal individual fault protection under partial high-band thinning

The [trusted-base distance](https://github.com/eliottcassidy2000/math/blob/e18c808c80ed192d669f6c0c14ee61d281ed4056/research/gauss-gilbreath-safe-bank-trusted-base-sharp-distance.md) compares the full high-band bank with its clean thinning. Here is the exact intermediate curve. In a varying block, any t of the power-of-two starts that include start 1 give distance **2t** at full lane length L and **t** at length L−1. It follows that in the width-256, 769-scan bank, all **ten** optional starts are necessary to guarantee correction of even one arbitrary wrong non-base report, although fewer starts can help against whole-band erasures.

## Distance for an arbitrary local subset

Use L=2^b and trust the weight-k base reports, so their known carries can be subtracted. An active block has coordinates y₁,…,y_(L−1), with zero at subscript ≥L. Let V be any subset of {1,2,4,…,L/2} containing 1 and t=|V|. Its reports in each chosen band are
```
R(v,j) = XOR_{h subset j} y_(v+h),  0≤j<L.
```
Each whole band has even weight, since all submasks h<L−1 occur an even number of times and y_(v+L−1) vanishes. The last-coordinate witness y_(L−1)=1 has exactly two ones in each chosen band, one of them at j=L−1, giving the upper bounds 2t and t.

For the lower bound at length L, use induction. Put M=L/2 and V₀=V∩[1,M). For b≥2 this subset still contains 1. The xor of the two halves of each v<M transcript is the same smaller bank on the tail y_(M+1),…,y_(2M−1): expand submasks according to whether they contain the M-bit.

- If that tail is nonzero, the lower-start bands have total weight at least 2|V₀| by induction. If the M-band is retained, its coefficient vector is nonzero there and has even transcript weight, costing at least two more.
- If the tail vanishes and y_M=1, the M-band, if present, is all ones, with weight L≥2t. If it is absent, the two halves of every chosen band agree. Each low half is nonzero: its Boolean zeta transform includes y_M at coefficient index M−v, which lies inside the low half. Thus every chosen band contributes at least two.
- If both the tail and y_M vanish, the nonzero lower vector has at least 2|V₀| hits in its smaller transcript, duplicated at length L. This gives at least 2t whether M is retained or not.

At b=1 the unique start yields a length-two repetition pair. Puncturing the final scan from every band removes at most half its even weight, so the distance at L−1 remains at least t and the same witness shows equality.

## Optimal placement with a fixed budget

In the [full-rank setting](https://github.com/eliottcassidy2000/math/blob/e322bae8ce98be514147c6b6f288a547a52bc164/research/weil-gilbreath-pruned-high-band-bank-rank-and-unique-thinning.md), the base and the start-1 band of each varying block are mandatory before buying redundancy. Write B for the number of varying blocks per lane (assuming B>0), and U for the optional bands purchased, between 0 and B(b−1). The same named choice is used at every residue lane. At full lane length, the best possible whole-code distance is
```
2 (1 + floor(U/B)).
```
It is attained by distributing extra starts evenly across the independent blocks; no placement can make their minimum count larger. If a shorter active lane of length L−1 is also present, omit the leading factor two. The exact identity follows because the trusted-base code has independent varying blocks and hence distance given by the smallest of their local distances.

For the width-256 bank with L=4 and B=10, U=0 through 9 all leave distance two. Only U=10 reaches distance four, so only then can one arbitrary wrong non-base report be corrected. At that point three individual non-base erasures are detectable/correctable as erasures. This is a worst-case statement: partial purchases still protect their covered blocks, and the [whole-band erasure curve](https://github.com/eliottcassidy2000/math/blob/e538b1650c312391f46625c6d6a27177d72aac91/research/ramanujan-gilbreath-pruned-band-exact-erasure-profile.md) measures a different loss. None of these statements protects corrupted base reports or estimates where primes supply odd drivers.

## Replay

The test enumerates all vectors and all subsets containing start 1 for b through 4, checking both the full and punctured lengths.

```js

function pop(x){let n=0;while(x){x&=x-1;n++}return n}
let rows=[];
for(let b=1;b<=4;b++){
 const L=1<<b,t=[];
 for(let i=0;i<b;i++){
  const v=1<<i,r=[];
  for(let j=0;j<L;j++){let x=0;for(let h=j;;h=(h-1)&j){if(v+h<L)x|=1<<(v+h-1); if(!h)break;}r.push(x)}
  t.push(r);
 }
 const mn=Array(1<<b).fill(Infinity),pen=mn.slice();
 for(let y=1;y<1<<(L-1);y++){
 const w=[],a=[];for(let i=0;i<b;i++){let bits=t[i].reduce((v,x,j)=>v|((pop(x&y)&1)<<j),0);w.push(pop(bits));a.push(pop(bits&((1<<(L-1))-1)))}
 for(let U=1;U<1<<b;U+=2){
  let s=0,p=0;for(let i=0;i<b;i++)if(U>>i&1){s+=w[i];p+=a[i]}
  mn[U]=Math.min(mn[U],s);pen[U]=Math.min(pen[U],p);
 }
 }
 rows.push([b,mn.map((v,i)=>i%2?v:null),pen.map((v,i)=>i%2?v:null)])
}

for(const [b,mn,pen] of rows)for(let U=1;U<1<<b;U+=2)
 if(mn[U]!==2*pop(U)||pen[U]!==pop(U))throw Error([b,U]);

console.log(rows);
```
