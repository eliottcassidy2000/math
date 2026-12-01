
"use strict";
const assert=require("node:assert/strict");
const m=x=>(x%5+5)%5;
function live(a,b){if(a===b)return false;if(a>=25&&b<25)[a,b]=[b,a];
 const i=Math.floor((a%25)/5),j=Math.floor((b%25)/5),x=a%5,y=b%5;
 if(a<25&&b>=25)return m(y-x-i*j)===0;
 return i===j&&(a<25?[1,4]:[2,3]).includes(m(y-x));
}
const basis=new Map();
for(let v=0;v<50;v++){
 let x=0n;for(let j=0;j<50;j++)if(live(v,j))x|=1n<<BigInt(j);
 while(x){const k=x.toString(2).length;if(!basis.has(k)){basis.set(k,x);break;}x^=basis.get(k);}
}
const L=[...basis.values()].map(x=>Number(x&0xffffffffn)),R=[...basis.values()].map(x=>Number(x>>32n));
function pc(v){v-=(v>>>1)&0x55555555;v=(v&0x33333333)+((v>>>2)&0x33333333);return Math.imul((v+(v>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
let a=0,b=0,h=Array(51).fill(0);
for(let i=0;i<2**L.length;i++){if(i){const k=31-Math.clz32(i&-i);a^=L[k];b^=R[k];}h[pc(a)+pc(b)]++;}
console.log(L.length,h.map((x,i)=>[i,x]).filter(([i,x])=>x&&i<=16));

assert.equal(L.length,22);assert.equal(h[7],50);assert.equal(h[12],1050);
assert(h.slice(1,12).every((n,i)=>((i+1)%2===1)||n===0));
const adj=Array.from({length:50},(_,u)=>Array.from({length:50},(_,v)=>live(u,v)));
const N=adj.map(r=>r.flatMap((x,i)=>x?[i]:[]));
const ns=new Uint8Array(50),T=[],counts={6:0,7:0,8:0};
function dfs(start){
 if(T.length>=6){
  counts[T.length]++;
  const J=N.flatMap((a,i)=>!T.includes(i)&&ns[i]===0&&a.every(j=>ns[j]<2)?[i]:[]);
  assert.equal(J.length,8-T.length);
  if(J.length===2){
    assert(!adj[J[0]][J[1]]);
    const U=N[J[0]].filter(k=>adj[J[1]][k]);
    assert.equal(U.length,1);assert.equal(ns[U[0]],0);
  }
 }
 if(T.length===8)return;
 for(let i=start;i<50;i++)if(ns[i]===0&&N[i].every(j=>ns[j]<2)){
  T.push(i);for(let v of N[i])ns[v]++;
  dfs(i+1);T.pop();for(let v of N[i])ns[v]--;
 }
}
dfs(0);
assert.deepEqual(counts,{6:21000,7:6000,8:750});
const sigma=n=>Array.from({length:n},(_,i)=>i+1).filter(x=>n%x===0).reduce((a,b)=>a+b,0);
const table=[3,5,7].map(p=>{
 const n=4*p, delta=sigma(n)-2*n,w=2*n,c=58-w;
 assert.equal(c,2+8*delta);
 const list=Math.min(c*c,w>c?Math.floor(c*(w-1)/(w-c)):Infinity);
 return [n,n+delta,delta,w,c,w*c,list];
});
assert.deepEqual(table,[[12,16,4,24,34,816,1156],[20,22,2,40,18,720,31],[28,28,0,56,2,112,2]]);
assert.equal(3250*(3250-1-57)/2,5187000);
console.log({HoffmanSingletonCaps:counts,aliquotCapTable:table});
