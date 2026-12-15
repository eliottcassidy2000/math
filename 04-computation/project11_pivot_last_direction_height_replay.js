"use strict";
const assert=require("node:assert/strict");
const mod=(a,p)=>(a%p+p)%p;
function choose(cost, rows, given) {
 const ord=given??cost.map((_,i)=>i).sort((a,b)=>cost[b]-cost[a]||a-b);
 const groups=cost.map(()=>[]), x=cost.map(()=>0);
 for(const row of rows){
   const j=[...ord].reverse().find(i=>mod(row.a[i],row.p)!==0);
   assert(j!==undefined);groups[j].push(row);
 }
 let bound=0;
 for(const j of ord){
   const G=groups[j];assert(G.every(r=>r.p>G.length));
   const allowed=Array.from({length:G.length+1},(_,t)=>t).find(t=>G.every(({p,a,b})=>mod(b+a.reduce((s,d,i)=>s+d*(i===j?t:x[i]),0),p)!==0));
   assert(allowed!==undefined);x[j]=allowed;bound+=G.length*cost[j];
 }
 return [x,bound];
}
let seed=79237;
const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;
let tested=0,sharp=0;
for(let t=0;t<30000;t++){
 const m=1+rnd(8), k=1+rnd(8), primes=[11,13,17,19,23,29,31,37],cost=Array.from({length:m},()=>1+rnd(30));
 const R=Array.from({length:k},(_,j)=>{
  const p=primes[j], a=Array.from({length:m},()=>rnd(3)?0:rnd(p));if(!a.some(Boolean))a[rnd(m)]=1;
  return {a,p,b:rnd(p)};
 });
 const [x,bound]=choose(cost,R);
 assert.equal(bound,R.reduce((s,r)=>s+Math.min(...cost.filter((_,i)=>r.a[i]!==0)),0));
 assert(x.reduce((s,v,i)=>s+Math.abs(v)*cost[i],0)<=bound);
 assert(R.every(r=>mod(r.b+r.a.reduce((s,a,i)=>s+a*x[i],0),r.p)!==0));tested++;
}
const small=[2,3,5,7,11,13,17,19].map((p,i)=>({p,b:0,a:Array.from({length:8},(_,j)=>+(i===j))}));
assert.equal(choose(Array(8).fill(1),small)[1],8); // p=2 works in a singleton group
for(let k=1;k<=7;k++){
 const R=small.slice(0,k).map(r=>({...r,a:r.a.slice(0,k)}));
 const [x,bound]=choose(Array(k).fill(1),R);
 assert.equal(bound,k);assert(x.every(v=>v===1));
 for(let i=0;i<5**k;i++){
   let n=i;const c=Array.from({length:k},()=>{let z=n%5-2;n=Math.floor(n/5);return z});
   if(R.every((r,j)=>mod(c[j],r.p)!==0)){assert(c.reduce((s,z)=>s+Math.abs(z),0)>=k);sharp++;}
 }
}
console.log({tested,sharp});
function peel(m,R){
 const remaining=[...R], L=[];
 while(remaining.length){
  const next=Array.from({length:m},(_,i)=>i).find(i=>{
   const loads=remaining.filter(r=>mod(r.a[i],r.p)!==0);
   return loads.length>0 && loads.every(r=>r.p>loads.length);
  });
  if(next===undefined) return [null,remaining];
  L.push(next);
  for(let i=remaining.length-1;i>=0;i--)if(mod(remaining[i].a[next],remaining[i].p)!==0)remaining.splice(i,1);
 }
 return [Array.from({length:m},(_,i)=>i).filter(i=>!L.includes(i)).concat(L.reverse()),[]];
}
function admissible(order, R){
 const G=order.map(()=>[]);
 for(const r of R){
   const j=order.findLast(i=>mod(r.a[i],r.p)!==0);
   G[j].push(r.p);
 }
 return G.every(g=>g.every(p=>p>g.length));
}
const perms=xs=>xs.length?xs.flatMap((v,i)=>perms(xs.filter((_,j)=>j!==i)).map(o=>[v,...o])):[[]];
let counts=[0,0];
for(let t=0;t<4000;t++) {
 const m=1+rnd(6), k=1+rnd(8), P=[2,3,5,7,11], R=Array.from({length:k},()=>{
 const p=P[rnd(P.length)],a=Array.from({length:m},()=>rnd(p)); if(!a.some(Boolean))a[rnd(m)]=1;
 return {p,a,b:rnd(p)};
 });
 const [ord,core]=peel(m,R);
 assert.equal(!!ord,perms(Array.from({length:m},(_,i)=>i)).some(o=>admissible(o,R)));
 if(ord) {
  assert(admissible(ord,R));
  const [x]=choose(Array(m).fill(1),R,ord);
  assert(R.every(({p,a,b})=>mod(b+a.reduce((s,v,i)=>s+v*x[i],0),p)!==0));counts[0]++;
 } else {assert(core.length);counts[1]++;}
}
const counter=[[2,[1,0,1]],[5,[1,1,0]],[7,[1,1,0]],[11,[1,1,0]],[13,[1,1,0]]].map(([p,a])=>({p,a,b:0}));
assert(!admissible([2,1,0],counter)); // weight decreasing puts all five at the cheapest direction
assert(admissible([0,1,2],counter)); // a feasible but more expensive order
assert.equal(choose([1,2,3],counter,[1,0,2])[1],7); // peel Z then Y; X unused in remaining tests
console.log({peelFeasible:counts[0],peelCores:counts[1]});
