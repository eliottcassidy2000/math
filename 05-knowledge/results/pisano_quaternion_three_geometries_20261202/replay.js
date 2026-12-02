"use strict";
const assert=require("node:assert/strict");
const id=Array.from({length:24},(_,i)=>i);
function perm(cycles){let p=id.slice();for(const c of cycles)for(let i=0;i<c.length;i++)p[c[i]]=c[(i+1)%c.length];return p;}
const g=perm([[1,6],[7,9,23,11],[2,20,12,16,8,22,10,14],[3,15,21,4,13,19,18,17]]);
const h=perm([[1,6],[9,11],[2,3,8,13],[4,20,17,22],[10,21,12,18],[14,15,16,19]]);
const comp=(a,b)=>b.map(i=>a[i]),pow=(a,n)=>n?comp(a,pow(a,n-1)):id;
assert.deepEqual(pow(g,8),id);assert.deepEqual(pow(h,2),pow(g,4));assert.deepEqual(comp(h,comp(g,pow(h,3))),pow(g,7));
const lab=new Map();
for(const [s,L] of [[1,[22,10,14,2,20,12,16,8]],[2,[13,19,18,17,3,15,21,4]]])for(let a=0;a<8;a++)lab.set(s+3*a,L[a]);
for(const [j,q] of lab){
 assert.equal(g[q],lab.get((j+3)%24));
 assert.equal(h[q],lab.get(((j%3===1?0:12)-j+24)%24));
}
const grp=[];for(let k=0;k<8;k++)grp.push(pow(g,k),comp(pow(g,k),h));
assert.equal(new Set(grp.map(x=>x.join())).size,16);
assert.equal(new Set(grp.map(x=>x[lab.get(4)])).size,16);
const pop=x=>{let v=0;while(x){x&=x-1;v++}return v;};
const mask=A=>A.reduce((x,i)=>x|(1<<i),0);
const mv=(p,x)=>p.reduce((z,j,i)=>(x&(1<<i))?z|(1<<j):z,0);
const gen=mask([11,9,7,6,5,1,0]), G=new Set();
for(let a=0;a<4096;a++){let x=0;for(let j=0;j<12;j++)if(a&(1<<j))x^=gen<<j;G.add(x|((pop(x)%2)<<23));}
assert.equal(G.size,4096);
for(const p of [g,h])for(const x of G)assert(G.has(mv(p,x)));
const O=mask([0,1,5,6,7,9,11,23]),T=O&~((1<<0)|(1<<1)|(1<<5)|(1<<6));
assert(G.has(O));
const sextet=new Set([T,...[...G].filter(x=>pop(x)===8&&(x&T)===T).map(x=>x^T)]);
assert.equal(sextet.size,6);
for(const p of [g,h])for(const x of sextet)assert(sextet.has(mv(p,x)));
for(let j=0;j<4;j++)assert(sextet.has(mask([...lab].filter(([i])=>i%4===j).map(([,q])=>q))));
const x=Math.SQRT1_2,dots=[...Array.from({length:8},(_,k)=>Math.cos(k*Math.PI/4)),...Array(8).fill(0)];
assert.deepEqual([x,0,-x,-1].map(q=>dots.filter(t=>Math.abs(t-q)<1e-12).length),[2,10,2,1]);
for(const k of [5,6,7,20,100]){
 const z=2*Math.cos(Math.PI/k),D=0.75-z*z/4,tr=z*z-1;
 assert(Math.abs(tr+4*D-2)<1e-12);
 assert.equal(Math.sign(Math.abs(tr-2)<1e-12?0:tr-2),Math.sign(k-6));
}
console.log("Verified explicit Golay permutations, quaternion orbit, and curvature trace boundary.");
