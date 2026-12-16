# Literal unit Newton switches attain the parity minimum through grade eleven

For each grade **5 through 11**, a signed switch can pay **exactly +1** in that binomial moment, vanish in all lower moments, and use exactly **2^r distinct sites**. The fifth and sixth use 32 and 64 sites in spans **247** and **291**. Higher-grade masks are much wider; this is an exact *support* result, not a shortest-span or on-board availability result.

The [odd-payment lower bound](https://github.com/eliottcassidy2000/math/blob/2b52dbb219fcd881e9ac5e4ff7482166557025d0/research/gilbreath-odd-newton-payment-sharp-parity-support.md) is sharp here: if P=(X−1)^r Q and Q(1)=1, then Q(−1) is odd, so |P(−1)|≥2^r. Each distinct signed slot contributes just one to the triangle bound. Existence for an odd payment is easier than existence for a literal unit; the latter is what the replay checks.

## Join two arithmetic centroids, not two identical footprints

For grade-k unit masks A,B, denote their grade-(k+1) binomial coefficients by a,b. Translating B by d changes its next coefficient to b+d, while keeping grade k equal to one. Thus
```
 translated(B,d) − A,   d=1+a−b
```
is a grade-(k+1) **unit**. The only physical question is whether the two supports are disjoint at that prescribed shift. If they are disjoint and both parents were optimal, the child is optimal too. Allowing different parents gives access to more shifts than repeatedly multiplying one stencil by X−1.

Start from the five reflected quartic unit patterns in the [physical availability census](https://github.com/eliottcassidy2000/math/blob/8113d18485a2f736d054bda0207ca34dc6ec96c5/research/gilbreath-octic-odd-unit-on-unreserved-boards.md). In particular the radii (36,60,90,120) and (43,67,77,123) have no consecutive sites after reflecting about zero. The stencil and its translate by one therefore comprise a fifth-grade unit. A corresponding fifth-grade unit from the final radius pattern in that table has a different next coefficient; their forced relative shift is −21 after normalizing both supports. They give the 291-span sixth-grade unit. All the higher certificates just reuse the same join and reflection operation; beam selection limits the replay size, not a proof of span optimality.

| Grade | Distinct flips | Constructed span |
|---:|---:|---:|
| 5 | 32 | 247 |
| 6 | 64 | 291 |
| 7 | 128 | 280694884 |
| 8 | 256 | 5918236924659913 |
| 9 | 512 | 3259239451756407566935874 |
| 10 | 1024 | 19288949404964761756168171820055523063995 |
| 11 | 2048 | 62867304769437850908773261795173479818706490626197841189776204596 |

## Exact replay

All addresses above the sixth grade are kept as BigInts. Every retained child is constructed from disjoint supports and checked at the binomial coefficients, independently of the leading-coefficient argument. The routine prints a recursive recipe and a complete signed mask; the recipe labels the seed rows from zero. Complement the signs to pay −1. This does not guarantee that any higher-grade mask lands on either actual octic board, and it concerns frozen flips only.

```js
const seeds=[
[[12,72,74,156],[13,55,89,155]],[[12,48,84,134],[25,35,89,133]],[[36,54,72,76],[35,59,65,79]],[[36,60,90,120],[43,67,77,123]],[[56,84,132,138],[47,101,115,145]]];
const ch=(n,k)=>{n=BigInt(n);let r=1n;for(let i=1n;i<=k;i++)r=r*(n-i+1n)/i;return r;};
const jet=(P,k)=>P.reduce((s,[x,e])=>s+BigInt(e)*ch(x,k),0n);
function norm(P,recipe,k){P=P.map(([x,s])=>[BigInt(x),s]).sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);let lo=P[0][0];return {P:P.map(([x,s])=>[x-lo,s]),recipe,k};}
function join(A,B){const k=A.k,d=1n+A.next-B.next;
 const S=new Set(A.P.map(x=>x[0]));if(B.P.some(x=>S.has(x[0]+d)))return null;
 return norm([...A.P.map(([x,e])=>[x,-e]),...B.P.map(([x,e])=>[x+d,e])],{A:A.recipe,B:B.recipe,d:String(d)},k+1);}
function bank(X,k,cap=100){
 const f=new Map();for(const e of X){for(const y of [e,norm(e.P.map(([x,s])=>[-x,(-1)**k*s]),{reflect:e.recipe},k)]){
 const key=y.P.toString();if(f.has(key))continue;y.next=jet(y.P,k+1);y.width=y.P.at(-1)[0]+1n;f.set(key,y);}}
 return [...f.values()].sort((a,b)=>a.width<b.width?-1:a.width>b.width?1:0).slice(0,cap);
}
function run(last,cap=100){
 let B=bank(seeds.map(([a,b],i)=>norm([...a.flatMap(x=>[[-x,1],[x,1]]),...b.flatMap(x=>[[-x,-1],[x,-1]])],{seed:i},4)),4);
 const out=[];
 for(let k=5;k<=last;k++){
 const C=[];for(const A of B)for(const b of B){const P=join(A,b);if(P)C.push(P);}
 B=bank(C,k,cap);if(!B.length)break;
 const w=B[0];if(jet(w.P,k)!==1n||Array.from({length:k},(_,i)=>jet(w.P,i)).some(Boolean))throw Error("jet");
 out.push({k,span:String(w.width-1n),N:B.length,recipe:w.recipe,mask:w.P.map(([x,e])=>[String(x),e])});
 }return out;
}
const out=run(11,16);
if(String(out.map(o=>o.k))!=="5,6,7,8,9,10,11" || out[0].span!=="247" || out[1].span!=="291")
 throw Error("unit witness table");
for(const o of out){
 const P=o.mask.map(([j,e])=>[BigInt(j),e]);
 if(P.length!==2**o.k||new Set(P.map(p=>p[0])).size!==P.length)throw Error("support");
 if(P.some(([x,e])=>e!==1&&e!==-1))throw Error("toggle sign");
 if(jet(P,o.k)!==1n||Array.from({length:o.k},(_,k)=>jet(P,k)).some(Boolean))throw Error("jet");
}
console.log(out.map(({mask,...proof})=>proof));
```
