# Two individually invisible spikes generate an unbounded dyadic apex

[One uncapped half-gap over cap five](https://github.com/eliottcassidy2000/math/blob/d561184f90dd8ca10ee05f21181bbf9e3c8c6cc2/research/littlewood-gilbreath-one-uncapped-spike-last-unbounded-depth.md) has a bounded apex at depth 128, independent of the spike. It does **not** follow that two interior uncapped gaps cancel there. The interaction can create the whole leading term, even under every prime wheel.

## The homogeneous obstruction dilates

Put a and b at positions 1 and 2 of a five-site tape, with zeros elsewhere. At (a,b)=(1,3), its depth-four apex is 2, whereas either spike in isolation has apex zero. For the operator D of consecutive absolute differences, zero insertion E satisfies D²E=ED on the infinite zero-padded tape, including on every valid even-start window of the finite tape. At even indices D² applied to (x,0,y) gives |x-y|; at odd indices the two absolute differences agree. Iterating the identity dilates the witness by 32: depth 128, marked positions 32 and 64, homogeneous leading coefficients 1 and 3, apex coefficient 2. This is not obtainable by checking how each site contributes in isolation.

## Exact cap-five and all-wheel splice

Use the admissible ordinary half-gap word
```
4512334245423343533432334212151513515333424543212453124332124545
```
and take its first 32, first 31 and all 64 gaps as the three ordinary arms. Their sums are 99, 94 and 198. Use marked half-gaps T−99 and 3T−94 between the arms. Their starting offsets, in half-gap coordinates, are then 0,T,4T. Choose T any positive multiple of the product of odd primes through 127. All arms fit the same omitted class at these primes; 129 gaps give only 130 sites, fewer than the next prime 131. This yields unbounded T with every wheel admissible. In fact the integer apex is exactly **2T−273** for T≥146, by eventual-affine folding below. Each spike alone on its zero background disappears at that dyadic depth; with fixed positive background its single-spike apex stays bounded as its magnitude grows. No genuine consecutive-prime realization is established.

```js
const A=[..."4512334245423343533432334212151513515333424543212453124332124545"].map(Number),P=[0];
for(const x of A)P.push(P.at(-1)+x);
for(let p=2;p<=65;p++){
 let ok=true;for(let j=2;j*j<=p;j++) if(p%j===0)ok=false;
 if(ok&&new Set(P.map(x=>2*x%p)).size===p)throw Error("wheel "+p);
}
function compile(row){let K=0;
while(row.length>1){const T=[];for(let i=0;i<row.length-1;i++){
 let a=row[i+1][0]-row[i][0],b=row[i+1][1]-row[i][1];
 if(a<0){a=-a;b=-b;}if(a)K=Math.max(K,Math.ceil(-b/a));else b=Math.abs(b);
 T.push([a,b]);}row=T;}return [...row[0],K];}
const L=A.slice(0,32),M=A.slice(0,31), c=x=>x.map(y=>[0,y]);
const row=[...c(L),[1,-P[32]],...c(M),[3,-P[31]],...c(A)];
if(String(compile(row))!=="2,-273,146")throw Error("affine fold");
```
