# Gold32: a forced replacement between neighboring budgets

[Euler's second-center census](https://github.com/eliottcassidy2000/math/blob/729ac57a33fb22199eee9cb749b35521fa28b5f1/research/euler-gold32-full-star-exterior-waivers-48-49.md) and the [two-slice frontier](https://github.com/eliottcassidy2000/math/blob/f31ec3c5491c3f6982dcff4647e800978899b569/research/elliptic-gold32-full-star-exterior-waiver-42.md) motivate comparing the actual named solutions across budgets. The ten full stars are one pinned semiaffine orbit. For **each fixed** full star the census is:

| Total waivers | Exterior planes | Maximizing families for that center |
|---:|---:|---:|
| 48 | 4 | 4 |
| 49 | 5 | 1 |
| 50 | 6 | 1 |
| 51 | 7 | 1 |
| 52 | 8 | 1 |
| 53 | 9 | 1 |

Exactly one budget-48 maximizer nests in the budget-49 maximizer. The unique budget-50 maximizer instead **deletes one plane and adds two** relative to the budget-49 maximizer. It also deletes one named waiver and adds two. At 51 the optimal family is exactly their union: the deleted plane and its named waiver return. Thus keeping every old plane prevents the step to 24 planes at budget 50, even though removing and reintroducing the one outsider solves the two adjacent budgets.

In particular, at center 1141 the 49 list contains four planes through 1338 and the exceptional plane (1574,1661,91). At 50 it contains those four and (1057,1338,283), (1333,1338,15), but not the exception. At 51 it contains all seven. The same statements hold under the stabilizer. Distinct full stars cannot both be included at these budgets: two distinct centers share at most one optimal plane, so both full stars would give at least 35 planes, contradicting the per-center maxima. Therefore no cross-center inclusion conceals a monotone 49→50 optimum.

The minimum one-way ladder regret over budgets 48–51 is exactly one plane, whether measured as the maximum per-step deficit or as the sum of deficits. For the upper bound, keep the four common exterior planes at 48 and 49, then take the 50 and 51 optima. Alternatively keep the 49 optimum unchanged at 50. Each policy loses one plane at only one budget. The lower bound is the forced nonnesting just proved.

The next step is more drastic. The unique optimum at **52 waivers** keeps the original 18-plane star but replaces **all seven** exterior planes. The secondary center changes from 1338 to 1480 in the chart with f=1141. Only three exterior waiver names survive: nine of the twelve leave, and ten new ones enter. At 53 all eight exterior planes and all thirteen exterior names persist, and a ninth exterior plane is added. In the representative chart that new plane is (1470,1789,835), not through 1480.

This is an instance of the [A06 coherence versus cost atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): independently optimal levels need not give an optimal persistent ladder. Pairwise counts alone would not certify that the union at 51 restores both actual named lists. The frontier here retains a full star, not an upper bound for the whole 410-plane block.

## Exact replay

Run the named residual union closure for one center; the order-ten pinned action transports it to the other nine. For a fixed union, selecting every eligible plane is optimal. Reachability of every exact union follows by adding its constituent sets in any order, and size-monotonicity makes the enumeration cutoff exact.

```js
const actual=(()=>{
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c};
const tr=x=>{let s=x,y=x;for(let i=1;i<5;i++){y=mul(y,y);s^=y}return s};
const G=[];
for(let i=0;i<11;i++){
 let w=0;
 for(let x=0;x<32;x++){
  let y=i<5?tr(mul(1<<i,x)):i<10?tr(mul(1<<(i-5),mul(x,mul(x,x)))):1;
  w|=y<<x;
 }
 G.push(w);
}
const W=[0];for(let g of G)W.push(...W.map(x=>x^g));
const t=35,a=W[t];
const B=W.flatMap((w,i)=>i&&i!==t&&i<(i^t)&&pc(w&~a)<7?[i]:[]);
if(B.length!==90||B.some(i=>pc(W[i]&~a)!==6))throw Error("residual set");
const score=new Map(),H={};
for(let f=1;f<2048;f++)if(!(pc(f&t)&1)){
 let v=B.reduce((s,u)=>s+1-2*(pc(f&u)&1),0);
 score.set(f,v);H[v]=(H[v]||0)+1;
}
const L=[...score.keys()].filter(x=>score.get(x)===-12);
if(Math.min(...score.values())!==-12||L.length!==70)throw Error("minimum Walsh layer");
let hits=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const m=score.get(L[i]^L[j]);
 if(m===-12)throw Error("additive triple");
 if(m===-10)hits++;
}
if(hits!==410||[11,1028,11^1028].reduce((s,f)=>s+score.get(f),0)!==-34)throw Error("sharp count");

const E=[],badset=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(score.get(L[i]^L[j])===-10){E.push([L[i],L[j],L[i]^L[j]]);badset.push(B.reduce((a,u,k)=>a+((pc(L[i]&u)%2===0&&pc(L[j]&u)%2===0)?1n<<BigInt(k):0n),0n))}
let D={},g={},Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(let [i,j,k] of E){D[i]=(D[i]||0)+1;D[j]=(D[j]||0)+1;g[k]=(g[k]||0)+1;}
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}


const U=badset.map(x=>[Number(x&0xffffffffn),Number(x>>32n&0xffffffffn),Number(x>>64n)]);
function bc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xF0F0F0F)*0x1010101)>>>24;}
const A=U.map(u=>u[0]),B1=U.map(u=>u[1]),C=U.map(u=>u[2]);
const permute=(x,map)=>map.reduce((w,i,j)=>w|(((x>>>j)&1)<<i),0);
const index=new Map(W.map((w,i)=>[w,i])),ib=new Map(B.map((r,i)=>[r,i])),G0=[];
for(let j=0;j<5;j++)for(let c=1;c<32;c++)for(let d=0;d<32;d++){
 let map=Array.from({length:32},(_,x)=>{let z=x;for(let k=0;k<j;k++)z=mul(z,z);return mul(c,z)^d;});
 if(permute(a,map)!==a)continue;G0.push(B.map(u=>{let z=index.get(permute(W[u],map));return ib.get(Math.min(z,z^35));}));
}
const orbit=(n,maps)=>{let S=new Set(Array.from({length:n},(_,i)=>i)),h={},classes=[];while(S.size){let x=S.values().next().value,O=new Set(maps.map(P=>P[x]));for(let r of O)S.delete(r);h[O.size]=(h[O.size]||0)+1;classes.push([...O]);}return {h,classes};};
const I=new Map(badset.map((x,i)=>[x,i]));const maps=G0.map(P=>badset.map(x=>I.get(P.reduce((s,j,i)=>s+((x>>BigInt(i)&1n)<<BigInt(j)),0n))));let BO=orbit(B.length,G0),EO=orbit(E.length,maps);

const f=1141, X=E.map((e,i)=>e.includes(f)?i:-1).filter(i=>i>=0);
const mates=new Set(maps.map(m=>X.map(i=>m[i]).sort((a,b)=>a-b).join(",")));
if(L.filter(f=>E.filter(e=>e.includes(f)).length===18).length!==10||X.length!==18||mates.size!==10||maps.some(m=>X.map(i=>m[i]).some(i=>i===undefined)))throw Error("full-star orbit");
const base=X.reduce((u,i)=>u|badset[i],0n),y=E.map((e,i)=>[i,badset[i]&~base]).filter(([i,d])=>d&&pop(d)<=14);
const cap={},Q=[0n],seen=new Set(Q);
for(let j=0;j<Q.length;j++){
 const u=Q[j],d=pop(u),x=y.filter(([i,v])=>(v&u)===v).map(([i])=>i);
 for(let k=Math.max(d,7);k<=14;k++){
  if(!cap[k]||cap[k][0].x.length<x.length)cap[k]=[];
  if(!cap[k].length||cap[k][0].x.length===x.length)cap[k].push({x,u:u.toString()});
 }
 for(const [,v] of y){const w=u|v;if(pop(w)<=14&&!seen.has(w)){seen.add(w);Q.push(w);}}
}
for(const k in cap)cap[k]=[...new Map(cap[k].map(q=>[q.x.join(","),q])).values()];
const near={};for(let k=7;k<14;k++){
 let T={};for(const a of cap[k])for(const b of cap[k+1]){
 let h=a.x.filter(i=>b.x.includes(i)).length,j=pop(BigInt(a.u)&BigInt(b.u));const key=h+"/"+j;T[key]=(T[key]||0)+1;
 }near[k]=T;
}
return {n:Q.length, counts:Object.entries(cap).map(([k,v])=>[+k,v[0].x.length,v.length]), steps:[near[9],near[10],near[11],near[12],near[13]]};
})();
if(JSON.stringify(actual)!=="{\"n\":124877,\"counts\":[[7,3,1],[8,3,21],[9,4,4],[10,5,1],[11,6,1],[12,7,1],[13,8,1],[14,9,1]],\"steps\":[{\"0/2\":1,\"4/9\":1,\"1/4\":1,\"2/6\":1},{\"4/9\":1},{\"6/11\":1},{\"0/3\":1},{\"8/13\":1}]}")throw Error(JSON.stringify(actual));
console.log(actual);
```
