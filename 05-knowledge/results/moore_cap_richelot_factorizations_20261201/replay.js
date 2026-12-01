"use strict";
const assert=require("node:assert/strict");
const n=50, mod=x=>(x%5+5)%5;
function edge(a,b){
 if(a===b)return false;if(a>=25&&b<25)[a,b]=[b,a];
 const i=Math.floor(a%25/5),j=Math.floor(b%25/5),x=a%5,y=b%5;
 if(a<25&&b>=25)return mod(y-x-i*j)===0;
 return i===j&&(a<25?[1,4]:[2,3]).includes(mod(y-x));
}
const G=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>edge(i,j)));
const N=G.map(r=>r.flatMap((x,i)=>x?[i]:[]));
const U=[],cnt=new Uint8Array(n);let caps=0,charts=0;
const touch=(a,b)=>a.some(x=>b.includes(x));
function check(){
 const M=N.flatMap((_,x)=>cnt[x]===2?[x]:[]),R=N.flatMap((_,x)=>cnt[x]===0&&!U.includes(x)?[x]:[]);
 assert.equal(M.length,28);assert.equal(R.length,14);
 const labels=M.map(x=>U.filter(u=>G[u][x]));
 const F=p=>M.flatMap((x,i)=>p===x||G[p][x]?[i]:[]);
 const rows=[...M,...R].map(F);
 const rowKeys=rows.map(r=>r.join(","));
 assert.equal(new Set(rowKeys).size,42);
 assert(rows.every(r=>r.length===4&&new Set(r.flatMap(i=>labels[i])).size===8));
 for(let i=0;i<M.length;i++){
  const hit=rows.filter(r=>r.includes(i));
  const left=hit.filter(r=>r!==rows[i]).map(r=>r.filter(j=>j!==i));
  assert.equal(left.length,5);
  assert.equal(new Set(left.flat()).size,15);
  for(const j of left.flat())assert(!touch(labels[i],labels[j]));
  const repeats=left.map(r=>r.filter(j=>rows[i].includes(j)).length).sort();
  assert.deepEqual(repeats,[0,0,1,1,1]);
  charts++;
 }
 const set=new Set(R), side=new Map([[R[0],0]]), queue=[R[0]];
 for(let k=0;k<queue.length;k++){
  const u=queue[k], nb=N[u].filter(v=>set.has(v));assert.equal(nb.length,3);
  for(const v of nb){
   if(!side.has(v)){side.set(v,1-side.get(u));queue.push(v);}
   assert.notEqual(side.get(v),side.get(u));
  }
 }
 assert.equal(queue.length,14);
 for(const u of R)for(const v of R)if(u<v&&side.get(u)===side.get(v))
  assert.equal(N[u].filter(x=>set.has(x)&&G[v][x]).length,1);
 caps++;
}
function dfs(start){
 if(U.length===8){check();return;}
 for(let i=start;i<n;i++)if(cnt[i]===0&&N[i].every(j=>cnt[j]<2)){
  U.push(i);for(const j of N[i])cnt[j]++;
  dfs(i+1);U.pop();for(const j of N[i])cnt[j]--;
 }
}
dfs(0);assert.equal(caps,750);assert.equal(charts,21000);
const N0=1539n,d=28n,mm=[1n,0n,28n,0n,1540n];
const conv=(a,b)=>Array.from({length:a.length+b.length-1},(_,i)=>a.reduce((s,x,j)=>s+x*(b[i-j]??0n),0n));
function certificate(f,p){
 const k=conv(f,conv(p,p)),num=k[5]*d**5n-k.slice(0,5).reduce((s,x,i)=>s+x*(N0*mm[i]-d**BigInt(i)),0n);
 return [num,k[5]*N0];
}
const [lo,L]=certificate([8n,1n],[-749n,-135n,47n]), [negHi,negH]=certificate([7n,-1n],[-382n,135n,31n]);
const hi=-negHi,H=-negH;
assert(8282n*L<lo&&lo<8284n*L);
assert(11218n*H<hi&&hi<11220n*H);
console.log({caps,charts,lowerPentagonsPerVertex:4142,upperPentagonsPerVertex:5609});
