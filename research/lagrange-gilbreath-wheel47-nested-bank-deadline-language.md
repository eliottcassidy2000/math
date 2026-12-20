# A deadline language for nested row-80 interval banks

**FINITE-EXACT, restricted instrument universe.** In [Euler's ordered bank](https://github.com/eliottcassidy2000/math/blob/9e4061d513e20f805701019916509c7d6a14ce72/research/euler-gilbreath-wheel47-one-nested-optimal-interval-bank.md) fix the purchase order of the fourteen **negative** endpoints, but let each partner be any of the twelve named positive cuts in that bank or neutral cut 0. Partners can repeat because the fourteen negative endpoints are different. Exactly **11,143,116,000** choices attain every exact interval optimum for rows 80–128. This is not a count over unrestricted rank intervals or over all negative orders.

There is a short rule for all the choices.

| Last slot by which the partner(s) must have appeared | Requirement |
|---:|---|
| 1 | 149686 or 149687 |
| 3 | 104065 and 149687 |
| 4 | 157674 |
| 10 | 225278 |
| 13 | 104077 and 235563 |
| 14 | 126171, 161445, 163628, 225965, 225970 |

There is no other restriction. In particular the very late cutoff does not force the specific first pairing in Euler's witness. First partner 149686 permits **149,711,040** full schedules; first partner 149687 permits **10,993,404,960**.

## Proof and replay

With opposite signs (and at the neutral endpoint) a correct mod-3 comparison forces each of its cut shifts to be zero. At each optimum depth, first discard the local bad options already hit by the purchased negative prefix. Each remaining option contributes the set of positive labels that hit it. The allowed positive prefixes must meet all these clauses. Removing duplicate clauses and supersets gives the deadlines above by accumulating the requirements at each length. The linked 47-wheel frontier includes every group option. Since singleton groups are independent and non-canceling under its frontier proof, missing a clause gives a real bad tape while covering all clauses suffices.

For the count, the state is the subset of positive labels already bought. A transition chooses one label and updates the subset, testing the clauses at the next deadline. Distinct choices leading to the same subset count as distinct ordered schedules. The forward/backward counts below verify the two possible first-slot populations as well as the total.

Use the 110,284-record replay in the [interval staircase](https://github.com/eliottcassidy2000/math/blob/aa8660309a91d858c8ff8a5b4f68c8b86c06029a/research/lagrange-gilbreath-wheel47-exact-interval-deadline-staircase.md) and replace its final analysis after the call to `certify` with the following.

```js
function count(T,A,N,P){
const H=(E,D,j)=>E.reduce((s,i,k)=>s+(i<j?D[k]:0),0),G=new Map();
for(const [g,t,E,D] of A){
 const n=N.map(j=>H(E,D,j)),p=P.map(j=>H(E,D,j));
 if(n.some(x=>x!==0&&x!==-1)||p.some(x=>x!==0&&x!==1))throw Error("side");
 const b=p.reduce((a,v,i)=>a|(v?1<<i:0),0);
 for(const w of T){if(!G.has(w.r))G.set(w.r,new Set());
  if(t<=w.first||n.slice(0,w.r).some(Boolean))continue;
  if(!b)throw Error("cannot pin "+[w.first,g]);
  G.get(w.r).add(b);
 }
}
const check=(k,m)=>[...(G.get(k)??[])].every(b=>b&m), B=[new Map([[0,1n]])];
for(let k=1;k<=N.length;k++){
 const m=new Map;
 for(const [s,c] of B[k-1])for(let j=0;j<P.length;j++){const t=s|(1<<j);if(check(k,t))m.set(t,(m.get(t)??0n)+c);}
 B.push(m);
}
const R=Array.from({length:N.length+1},()=>new Map());for(const m of B[N.length].keys())R[N.length].set(m,1n);
let choice=Array.from({length:N.length},()=>Array(P.length).fill(0n));
for(let k=N.length-1;k>=0;k--)for(const [s,c] of B[k]){
 let z=0n;for(let j=0;j<P.length;j++){const m=s|(1<<j),v=R[k+1].get(m)??0n;if(v){
  z+=v; choice[k][j]+=c*v;
 }}if(z)R[k].set(s,z);
}
return {total:R[0].get(0).toString(),roll:B.map(m=>[m.size,[...m.values()].reduce((a,b)=>a+b,0n).toString()]),
 choices:choice.map((q,k)=>[N[k],q.flatMap((c,j)=>c>0n?[[P[j],c.toString()]]:[])]),
 constraints:[...G].map(([k,V])=>[k,[...V].sort((a,b)=>a-b)])};
}
const T=[{"first":80,"r":14},{"first":84,"r":13},{"first":88,"r":10},{"first":90,"r":8},{"first":92,"r":7},{"first":94,"r":6},{"first":96,"r":4},{"first":97,"r":3},{"first":114,"r":2},{"first":116,"r":1},{"first":128,"r":0}], N=[224659,149679,202317,31554,104073,235564,141332,189715,100985,256419,99445,152542,161438,235590], P=[0,104065,104077,126171,149686,149687,157674,161445,163628,225278,225965,225970,235563];
const A=v.late.map(([g,t,E])=>[g,t,E,E.map(i=>v.d[i]/2)]);
const z=count(T,A,N,P);
if(z.total!=="11143116000"||JSON.stringify(z.choices[0])!=="[224659,[[149686,\"149711040\"],[149687,\"10993404960\"]]]")throw Error("schedule census");
const firstSeen=new Set(), expected=[[1,[48]],[3,[2,32]],[4,[64]],[10,[512]],[13,[4,4096]],[14,[8,128,256,1024,2048]]], actual=[];
for(const [k,W] of z.constraints.sort((a,b)=>a[0]-b[0])){
 const min=W.filter((b,i)=>!W.some(a=>a!==b&&(a&b)===a));
 const next=min.filter(b=>![...firstSeen].some(a=>(a&b)===a));
 if(next.length)actual.push([k,next]);
 next.forEach(b=>firstSeen.add(b));
}
if(JSON.stringify(actual)!==JSON.stringify(expected))throw Error("deadline language");
```
