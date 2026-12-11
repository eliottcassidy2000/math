# Common-port contractions exactly preserve Hamilton-mate overlap ratios

2026-12-11. Euler's uniform-cap proof uses the union of Hamilton-mate neighborhoods in the graph of perfect matchings. [The two saturated eight-port cuts](kaczynski_hajos_eight_port_saturated_cap_types_20261211.md) suggest an exact simplification when several types share port edges. It works for a whole family, not just a pair.

Let a family of matchings on 2r ports have the same r−s specified edges B. Delete their endpoints to view the family on the other 2s ports. For any candidate partner Q, the graph made of Q and B has paths between the remaining ports and possibly closed cycles among the deleted ports. If there is a closed cycle, Q is incompatible with *every* family member; otherwise the paths contract to a residual matching Q'. Its compatibility signature against the family is unchanged. Every fixed Q' has exactly

    L(r,s) = 2^(r−s) (r−1)!/(s−1)!

such lifts. Thus the size of any Boolean combination of compatibility events which requires at least one compatible member, including the union, intersection, exact nonempty signature and exclusive neighborhoods, is exactly multiplied by L(r,s) from the smaller graph. In particular normalized neighborhood-overlap ratios, relative to the Hamilton-mate degree, do not change.

## Counting the fibers

Orient each edge of Q' by a fixed port order. To lift Q', distribute the r−s distinguishable edges of B among its s paths. Each path may receive zero edges. Order the B edges within each path and independently orient every inserted edge. The Q edges are then forced along every chain, including the single Q edge on an empty chain. Conversely every candidate without a closed cycle is recovered exactly once by this process. There are binom(r−1,s−1) length compositions times (r−s)! orders and 2^(r−s) orientations.

This also gives the all-zero signature: count total matchings minus the scaled nonempty-signature counts, not as a scaled residual count alone. In particular arbitrary all-zero signature tests do not silently drop private cycles.

## Pair overlap table through six active edges

For two distinct types, delete all common edges. The residual overlap depends only on the cycle partition of their alternating union (simultaneous port relabeling preserves that partition). Let d_s=2^(s−1)(s−1)! be the residual mate degree. Exact small counts of common mates are:

| Active edges s | Alternating half-lengths | Common mates | d_s |
|---:|---|---:|---:|
|2|2|1|2|
|3|3|4|8|
|4|2+2 or 4|20|48|
|5|2+3; 5|144; 148|384|
|6|2+2+2; 2+4; 3+3; 6|1312; 1344; 1368; 1348|3840|

Thus every pair differing in precisely two or three edges has a union of size exactly 3d_r/2 at *every* terminal count, much larger than the worst-case lower bound d_r+d_r/(2r−2) for arbitrary pairs. A pair differing in four has union 19d_r/12. The table does not assert that 3d_r/2 is a universal minimum.

```js
function match(S,a,out){
 if(!S.length){out.push(a);return;}
 for(let j=1;j<S.length;j++){
  const A=a.slice();A[S[0]]=S[j];A[S[j]]=S[0];
  match(S.filter((_,i)=>i!==0&&i!==j),A,out);
 }
}
function parts(A,B){
 let m=0,P=[];
 for(let i=0;i<A.length;i++)if(!(m>>i&1)){
  let c=0,j=i;do{m|=(1<<j)|(1<<A[j]);j=B[A[j]];c++;}while(j!==i);
  P.push(c);
 }
 return P.sort((a,b)=>a-b).join(",");
}
const want={2:{"2":1},3:{"3":4},4:{"2,2":20,"4":20},
5:{"2,3":144,"5":148},6:{"2,2,2":1312,"2,4":1344,"3,3":1368,"6":1348}};
for(let r=2;r<=6;r++){
 const V=[],m=Array.from({length:2*r},(_,i)=>i^1);
 match(m.map((_,i)=>i),[],V);
 const U=V.filter(A=>parts(m,A)===String(r)),P=new Map;
 for(const A of V){const p=parts(m,A);if(!p.split(",").includes("1")&&!P.has(p))P.set(p,A);}
 if(P.size!==Object.keys(want[r]).length)throw Error("partitions");
 for(const [p,A] of P)if(U.filter(B=>parts(A,B)===String(r)).length!==want[r][p])
  throw Error("overlap");
}
```
