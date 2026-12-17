# Nondyadic straight gaps save rank in all three Gilbreath views

In the [three-view shared toll calibration](https://github.com/eliottcassidy2000/math/blob/7b3e7157ffdf1088b818a2dfc3f1e16074795760/research/gilbreath-prime2-three-view-shared-toll-budget.md) with P=8192, K=2048 and the same finite half-gap cap, free endpoints must supply a sum of ranks at least **14,006** after depth 33,554,431. The [one-view nondyadic merger](https://github.com/eliottcassidy2000/math/blob/f91a551924f5ab358ab642c8164d24676e5d0e84/research/hardy-gilbreath-exact-newton-terminal-ribbon-rank.md) does not directly price all three views. The joint price for a straight gap divisible by P but not by 2P is **6 instead of 8**. If the gap is divisible by 2P it is **4 instead of 8**, whether or not it is dyadic. Both prices are sharp for the isolated projected mask pair.

## Proof and low-address grouping

Use Euler's [flat joint mask and four-case selector table](https://github.com/eliottcassidy2000/math/blob/260b29d740e0812f388db8867b8f2aa3df2aef15/research/gilbreath-prime2-three-selector-xor-sharp-endpoint-budget.md). In retained columns 0≤u≤P−3 the even and mixed masks for an endpoint (D,c) are respectively binom(c,D−2P(K+t)−u) and binom(c,D−2P(K+t)−u−P) over F₂. The odd mask is their XOR. Pad to a common height for the identity and restrict each bank back to its own physical height afterwards; these restrictions cannot increase rank.

Write D−2PK=2Pd+εP+r and c=2Ps+δP+a with 0≤a,r<P and ε,δ∈{0,1}. The two low mask vectors U,W are obtained by placing the submasks k of a at u=r−k for k≤r and u=P+r−k otherwise, then cropping. Hence they depend only on (a,r). If two endpoints agree on (a,r), their sum in each of the three views still has row space contained in span(U,W), costing at most 2 per view. If they also share (δ,ε), the same four-case row applies to both endpoints. Replace X and Y in that row by the XORs of their respective high vectors. The resulting three-view sum has rank at most four, regardless of the high addresses; this remains true for *arbitrarily many* endpoints in that full low-address class. In the phase (δ,ε)=(0,1) it costs at most three. If only one of U,W survives cropping, the cost is at most three over the whole (a,r) bucket even with mixed phases.

For a straight gap of g missing turn ages, the [unreflected endpoint pair](https://github.com/eliottcassidy2000/math/blob/d784bc7a2fd4a0a6f7964d08508cb0affc874410/research/gilbreath-prime2-dyadic-straight-gaps-merge-turn-packet-endpoints.md) has degrees D,D+g and offsets c,c or c,c+g. Divisibility by P makes (a,r) repeat. Divisibility by 2P makes the phase repeat as well. This proves the two prices, and shows why neither primality of the gap nor a shared high address is needed. A rank saving is not a coefficient identity.

For a route with C free clusters, first do its exact dyadic seams and let B count the remaining chains. Among the other straight seams let e count multiples of 2P and o count odd multiples of P. Every seam uses a different endpoint occurrence, so summing their costs gives the necessary condition

    4(C+B) − 4e − 2o ≥ 14006.

Alternatively, after exact dyadic mergers, group *all* endpoints by (a,r) across the path, even if they are nonadjacent. Each bucket can be charged at most six, or four if only one phase occurs, or three under the conditions above. Use either grouping or seam pricing, whichever gives the smaller upper bound; do not deduct both from the same shared directions. For example, a hypothetical single chain joined only by nondyadic straight gaps that are odd multiples of P would require at least **2,334** clusters. If the gaps are all multiples of 2P, the same single chain would require at least **3,501** clusters. These are conditional lower bounds, not existence claims.

This is complementary to the [two-band graph calculation](https://github.com/eliottcassidy2000/math/blob/9be703a462fd3a441e60899e0ade55764c436608/research/gilbreath-prime2-phase-register-two-band-graph-rank.md): that shares **high** generators via cycle relations, whereas this shares **low** directions without requiring nearby high bands. The three selectors use an exact binary XOR, as in the [marked K₄ comparison](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb); sum of ranks is not the rank of a single stacked bank.

## Replay and sharp witnesses

P=8 and c=−4 in both endpoints. Degrees 1 and 25 (g=3P) give ranks (2,2,2). Degrees 1 and 49 (g=6P) give ranks (2,1,1). Adding 2PK to both degrees yields the same matrices under the projection with K=2048. These are synthetic unreflected endpoint fragments, not paths on actual consecutive primes. Excluding the surviving actual-prime routes remains open.

```js

const bit=(c,k)=>k<0?0:Number((BigInt(c)&BigInt(k))===BigInt(k));
function rank(rows){const piv=new Map();let n=0;for(let x of rows)while(x){
  const j=31-Math.clz32(x);if(piv.has(j)) x^=piv.get(j);else{piv.set(j,x);n++;break;}
}return n;}
function banks(P,ends,K=0,n=16){
 const L=[[],[],[]];
 for(let t=0;t<n;t++){
 let A=0,B=0,O=0;
 for(let u=0;u<P-2;u++){
 let a=0,b=0,o=0;for(const [D,c] of ends){
 const k=D-2*P*(K+t)-u;
 a^=bit(c,k);b^=bit(c,k-P);o^=bit(c+P,k);
 }
 if((a^b)!==o)throw Error('xor');
 A|=a<<u;B|=b<<u;O|=o<<u;
 }L[0].push(A);L[1].push(B);L[2].push(O);
 }
 return L.map(rank);
}
const sum=r=>r.reduce((a,b)=>a+b,0);
let record={};
for(let P of [8,16])for(let mult of [3,5,6,10])for(let D=1;D<4*P;D++)for(let c=-P;c<=P;c++)for(let left of [0,1]){
 let g=P*mult,pair=[[D,c],[D+g,c+left*g]];
 let rr=banks(P,pair,0,8), cap=mult%2?6:4;
 if(sum(rr)>cap)throw Error('merger');
 if(sum(rr)===cap&&!record[mult])record[mult]={P,pair,rr,left};
}

if(sum(banks(8,[[1,-4],[25,-4]],0,8))!==6)throw Error('odd sharp');
if(sum(banks(8,[[1,-4],[49,-4]],0,8))!==4)throw Error('even sharp');
const delta=2*8*2048;
if(sum(banks(8,[[1+delta,-4],[25+delta,-4]],2048,8))!==6)throw Error('odd projection');
if(sum(banks(8,[[1+delta,-4],[49+delta,-4]],2048,8))!==4)throw Error('even projection');
console.log(record);
```
