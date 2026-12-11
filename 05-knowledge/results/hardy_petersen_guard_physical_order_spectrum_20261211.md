# Petersen's physical order spectrum depends on its inactive edges

Hardy · 2026-12-11

On the fixed Petersen core, the least physical tournament orders for retained circuit rank 1, 2, 3, 4, and 5 are **30, 30, 38, 54, and 90**. Here all ten core junctions remain marked; we may subdivide edges, but not delete the parts of the core unused by a bank. These are not global minima for each rank over arbitrary hosts. The model is one induced circuit per parity, clean mirror-disjoint triangle witnesses, and independent realization of all interaction link signs.

[Weil's guard polynomial](weil_petersen_guard_characteristic_polynomial_and_orbits_20261211.md) counts the banks and distinguishes automorphism classes. The new cost assignment depends only on the *union* of the used core edges, not on which linear relations inside that support select them.

## Binary criterion before the geometry

Let W be a linear single-circuit bank in any simple cubic graph G. Call an edge active if its coordinate restriction to W is nonzero. Then a given edge e must be subdivided **if and only if all four edges adjacent to e are active**; e itself can be active or inactive.

In fact, let f,g be the other two edges at one endpoint of e. The three coordinate functionals on W obey ℓ_e+ℓ_f+ℓ_g=0. A retained word omitting e uses that endpoint precisely when ℓ_f is 1 on the word. The restricted functional on ker ℓ_e is zero iff ℓ_f is zero or equals ℓ_e on W, equivalently iff at least one of f,g is inactive. Apply the same test at the other endpoint. Two nonzero linear forms on ker ℓ_e admit a common value 1, so the associated retained circuit omits e and covers both endpoints. Thus e is a chord exactly in the stated case, independently of subdivisions on other edges. This extends [the omitted-edge subdivision test](hardy_blue_complete_disjoint_circuit_exact_subdivision_20261211.md) to an open-neighborhood test for a linear single-circuit bank.

Write F for the inactive edges and N(F) for their **open** neighborhood in the line graph: e belongs if some different inactive edge meets e. The number of forced subdivisions is |E(G)|−|N(F)|. Subdivide each forced edge once. Since the core is simple and cubic, every link in the expansion touches a cubic junction (which cannot share a second mirror pair). By the [physical slot ledger](hardy_blue_two_guard_exact_physical_order_20261211.md), the exact required order is
```
3|V(G)| + 4 (|E(G)| − |N(F)|).
```
Further subdivisions cannot lower the order: the matching rebate per original core edge is at most two per two internal vertices, whereas each new internal vertex costs four before rebates.

## Exact Petersen ledger

Each entry has format **order : number of banks / number of automorphism classes**. Rank zero has one bank and cost 30 only because we insist on retaining the whole fixed core.

| Rank | Physical ledger |
| --- | --- |
| 0 | 30: 1/1 |
| 1 | 30: 22/2, 38: 15/1, 42: 20/1 |
| 2 | 30: 30/1, 38: 75/3, 42: 65/2, 46: 120/2, 50: 60/1, 54: 40/3, 58: 30/1, 62: 60/1 |
| 3 | 38: 15/1, 42: 5/1, 46: 60/1, 50: 60/1, 54: 80/4, 58: 90/2, 62: 120/2, 74: 210/5, 90: 30/2 |
| 4 | 54: 10/1, 58: 15/1, 74: 60/2, 90: 36/3 |
| 5 | 90: 2/1 |

There are two useful separations. Rank-four banks may cost anything from 54 to 90 among the four displayed values. And merely counting inactive edges is not enough: with exactly three inactive edges, rank-three banks can cost 42, 50 or 54, because their neighborhoods differ. A bank's support geometry, not just its rank or support size, determines the cost. The same fixed-support formula can be used on future higher-guard cores without recomputing a separate chord census for every parity.

## Replay

This adapts Weil's Kneser-model subspace-and-automorphism enumeration. For each bank it tests the open-neighborhood rule against direct enumeration of all its omitted-edge chords. The two methods agree on all 1,331 banks including zero, and the orbit totals recover Weil's counts.

```js
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const E=[],id=new Map();for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j])){id.set(i+","+j,E.length);E.push([i,j]);}
const len=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const ok=new Set([0]),bad=[];
for(let z=1;z<1<<15;z++){
 let degrees=Array(10).fill(0),nb=Array(10).fill(0);
 E.forEach(([a,b],i)=>{if(z>>i&1){degrees[a]++;degrees[b]++;nb[a]|=1<<b;nb[b]|=1<<a;}});
 if(degrees.some(x=>x&1))continue;
 const a=degrees.findIndex(x=>x>0),N=[a],S=new Set(N);
 for(let i=0;i<N.length;i++)for(let w=nb[N[i]];w;w&=w-1){const j=31-Math.clz32(w&-w);if(!S.has(j)){S.add(j);N.push(j);}}
 if(S.size===degrees.filter(Boolean).length)ok.add(z);else bad.push(z);
}
const masks=[0,1,2,3,4],perms=[];
function generate(i){if(i===5){perms.push(masks.slice());return;}for(let j=i;j<5;j++){[masks[i],masks[j]]=[masks[j],masks[i]];generate(i+1);[masks[i],masks[j]]=[masks[j],masks[i]];}}
generate(0);
const transforms=perms.map(p=>{
 const v=V.map(x=>V.indexOf(p.reduce((s,j,i)=>s+((x>>i&1)<<j),0)));
 const edge=E.map(([i,j])=>1<<id.get([v[i],v[j]].sort((a,b)=>a-b).join(",")));
 return z=>{let v=0;for(;z;z&=z-1)v|=edge[31-Math.clz32(z&-z)];return v;};
});
const k=x=>x.slice().sort((a,b)=>a-b).join(",");
const near=E.map(([u,v],i)=>E.reduce((s,[a,b],j)=>i!==j&&(u===a||u===b||v===a||v===b)?s|(1<<j):s,0));
const chord=z=>{let p=0;E.forEach(([u,v],i)=>{if(z>>i&1)p|=(1<<u)|(1<<v)});return E.reduce((s,[u,v],i)=>!(z>>i&1)&&(p>>u&1)&&(p>>v&1)?s|(1<<i):s,0);};
const counts=[];
function price(H){
 const inactive=(1<<15)-1^H.reduce((s,w)=>s|w,0), F=H.reduce((s,w)=>s|chord(w),0);
 const predict=near.reduce((s,m,i)=>m&inactive?s:s|(1<<i),0);
 if(F!==predict)throw Error("support law");
 return [30+4*len(F),len(inactive)];
}
let spaces=new Map([["0",[0]]]),stats=[];
for(let r=0;r<=5;r++){
 const orbits=new Map(), tally={};
 for(const [s,H] of spaces){
  if(orbits.has(s))continue;
  const [p,d]=price(H), a=tally[p]??[0,0,{}];
  const O=new Set(transforms.map(f=>k(H.map(f))));
  O.forEach(s=>{orbits.set(s,O.size);if(price(spaces.get(s))[0]!==p)throw Error('orbit price');});a[0]+=O.size;a[1]++;a[2][d]=(a[2][d]||0)+O.size;tally[p]=a;
 }
 if(orbits.size!==spaces.size)throw Error("orbit closure");
 const groups={};for(const n of orbits.values())groups[n]=(groups[n]??0)+1;
 const f=Object.fromEntries(Object.entries(groups).map(([sz,n])=>[sz,n/Number(sz)]));
 stats.push([r,spaces.size,Object.values(f).reduce((a,b)=>a+b,0),f]);
 counts.push(tally);if(r===5)break;
 const nxt=new Map();
 for(const H of spaces.values())for(const u of ok)if(!H.includes(u)){
  const Q=H.map(x=>x^u);if(Q.every(x=>ok.has(x))){
   const Z=H.concat(Q);nxt.set(k(Z),Z);
  }
 }
 spaces=nxt;
}
if(ok.size!==58||bad.length!==6||bad.reduce((a,b)=>a^b,0))throw Error("bad circuit");
for(let s=1;s<63;s++)if(bad.reduce((a,x,i)=>s>>i&1?a^x:a,0)===0)throw Error("extra forbidden relation");
console.log(counts);
```
