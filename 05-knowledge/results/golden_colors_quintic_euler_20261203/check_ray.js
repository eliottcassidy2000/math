"use strict";
const assert=require("node:assert/strict");
const mod=(x,p)=>(x%p+p)%p;
const cnt={a:0,b:0,c:0,d:0}; let first;
for(let p=2;p<5000;p++){
 if(p===5 || Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 let r=0; for(let x=0;x<p;x++)if(mod(((mod(x*x-5,p)*mod(x*x,p)+5)%p)*x-3,p)===0)r++;
 if(p%5===1){
   let a=0,b=1; for(let i=0;i<(p-1)/5;i++)[a,b]=[b,(a+b)%p];
   assert.equal(r,a===0?5:0);
   if(a===0) first??=p;
   cnt[a===0?"a":"b"]++;
 }else{assert.equal(r,1);cnt[p%5===4?"c":"d"]++;}
}
assert.equal(first,211);
assert.deepEqual(cnt,{a:29,b:134,c:163,d:342});
const e=[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]];
const adj=(m,v)=>e.reduce((s,[a,b],i)=>s+(((m>>i)&1)&&(a===v||b===v)?1:0),0);
const PS=Array.from({length:512},(_,i)=>i).filter(m=>[0,1,2,3,4].every(v=>adj(m,v)===2));
assert.equal(PS.length,6);
const small=(u,v)=>{
 const w=u&v,z=u&(1023^v);
 return (w.toString(2).match(/1/g)||[]).length===2?w:z;
};
function missing(u,v){
 let W=small(u,v),V=small(1023^u,v);
 const f=m=>[0,1,2,3,4].filter(x=>adj(m,x)===0);
 assert.deepEqual(f(W),f(V));assert.equal(f(W).length,1);return f(W)[0];
}
function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b]));}
function shift(m,p){
 return e.reduce((v,[a,b],i)=>{if(!((m>>i)&1))return v;const j=e.findIndex(([x,y])=>(x===p[a]&&y===p[b])||(x===p[b]&&y===p[a]));return v|(1<<j)},0);
}
const pp=perm([0,1,2,3,4]);let checks=0;
for(const P of PS)for(const Q of PS)if(P!==Q)for(const p of pp){
 assert.equal(missing(shift(P,p),shift(Q,p)),p[missing(P,Q)]);checks++;
}
assert.equal(checks,3600);
for(const [n,c] of [[1,3],[2,7],[3,18],[5,123],[7,843]]){
 let count=0;
 for(let s=0;s<3**n;s++){
   let d=Array.from({length:n},(_,j)=>Math.floor(s/3**j)%3);
   if(d.every((x,i)=>!(x===1&&d[(i+1)%n]===2)))count++;
 }
 assert.equal(count,c);
}
const add=(a,b)=>a.map((v,i)=>mod(v+b[i],5));
const mul=(a,b)=>a.map((_,i)=>mod(a.slice(0,i+1).reduce((s,v,j)=>s+v*b[i-j],0),5));
const scale=(a,k)=>a.map(x=>mod(k*x,5));
const chi=a=>{const s=[0,1,3,2,4][a[0]];const z=add(scale(a,s),[4,0,0,0]);return mod(add(add(z,scale(mul(z,z),2)),scale(mul(z,mul(z,z)),2)).reduce((v,w)=>v+w),5);};
const units=Array.from({length:625},(_,j)=>[0,1,2,3].map(i=>Math.floor(j/5**i)%5)).filter(x=>x[0]);
for(const a of units)for(const b of units)assert.equal(chi(mul(a,b)),mod(chi(a)+chi(b),5));
assert.equal(chi([1,1,0,0]),0);
assert.equal(chi([3,0,1,4]),0); // phi=1+zeta+zeta^-1
assert.equal(units.filter(a=>chi(a)===0).length,100);
console.log({first,cnt,checks,logProducts:units.length**2});
