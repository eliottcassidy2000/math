'use strict';
const assert=require('node:assert/strict');

function gfMul(x,y,d,poly){
 let v=0,Q=1<<d;while(y){if(y&1)v^=x;y>>=1;x<<=1;if(x&Q)x^=poly;}return v;
}
function chart(d,poly){
 const q=1<<d,p=[0,1];
 for(let i=2;i<q;i++)p.push(gfMul(p[i-1],2,d,poly));
 if(new Set(p).size!==q)return null;
 const D=Array.from({length:q-1},(_,i)=>p[i]^p[i+1]),h=D.lastIndexOf(1);
 const dirs=D.slice();dirs[h]=1^p.at(-1);
 return {p,D,h,dirs};
}
const c=chart(3,13);
const parity=x=>{let a=0;while(x){a^=x&1;x>>=1;}return a;};
const find=(dirs,q)=>Array.from({length:q-1},(_,k)=>k+1).filter(k=>dirs.every((s,i)=>parity(s&k)===(1-i%2)));
const tail=[3,6,7], perms=[];
for(const a of tail)for(const b of tail)if(b!==a)for(const d of tail)if(d!==a&&d!==b){
 const p=[0,1,2,4,5,a,b,d],D=p.slice(0,-1).map((v,i)=>v^p[i+1]);
 const out=[];
 for(let j=0;j<7;j++)for(let v=1;v<=7;v++){
  const E=D.map((d,i)=>i===j?v:d);
  if(new Set(E).size===7&&E[j]===(E[0]^E[2])&&find(E,8).length)out.push([j,v,find(E,8)]);
 }
 perms.push({tail:[a,b,d],distinct:new Set(D).size,out});
}
const fam=[];
for(let d=2;d<=7;d++){
 const q=1<<d;let prim=0,succ=[];
 for(let u=q+1;u<2*q;u+=2){
  const z=chart(d,u);if(!z)continue;prim++;
  const a=find(z.dirs,q);if(a.length)succ.push([u,z.h,a]);
 }
 fam.push({d,prim,succ});
}

assert.deepEqual(c.p,[0,1,2,4,5,7,3,6]);
assert.deepEqual(c.dirs,[1,3,6,7,2,4,5]);
assert.deepEqual(find(c.dirs,8),[3]);
assert.equal(perms.filter(p=>p.out.length>0).length,1);
assert.deepEqual(fam.map(f=>[f.d,f.succ.length]),[[2,1],[3,2],[4,0],[5,0],[6,0],[7,0]]);
const plus=Array.from({length:8},(_,i)=>(8+7*i)%16);
const minus=Array.from({length:8},(_,i)=>(1+9*i)%16);
const edges=[];
for(let i=0;i<7;i++)edges.push([plus[i],minus[i]],[minus[i],plus[i+1]]);
const plus16=c.p.map(x=>8+x);
const lines=Array.from({length:7},(_,i)=>plus16[i]^plus16[i+1]^c.dirs[i]);
assert.deepEqual(lines,[0,0,0,6,0,0,0]);
assert.equal(c.dirs[3],c.dirs[0]^c.dirs[2]);
assert.equal(c.dirs[2],plus16[0]^plus16[7]);
assert.equal(c.dirs[3],c.dirs[1]^c.dirs[5]);
assert.equal(c.dirs[3],c.dirs[4]^c.dirs[6]);
const seam=Array.from({length:7},(_,i)=>plus[i]+minus[i]);
assert.deepEqual(seam,c.dirs.map(x=>17+8*(1-2*parity(x&3))));
assert.equal(seam.reduce((a,b)=>a+b,0),111);
assert.equal(edges.filter(([x,y])=>x+y===16).length,7);
const legal=Array.from({length:8},(_,i)=>i).filter(i=>!(i&(i>>1)));
assert.deepEqual(c.p.slice(0,5),legal);
const S=x=>{
 const a=x&1,b=x>>1&1,c=x>>2&1;
 return (c^((1^a)&(1^b^c)))|(a<<1)|((b^c)<<2);
};
assert(c.p.every((x,i)=>S(x)===c.p[(i+1)%8]));
assert.equal(S(0)^S(1)^S(2)^S(3),1);
function best(d,poly){
 const q=1<<d,z=chart(d,poly);assert(z);
 let lo=q, lin=0;
 for(let k=1;k<q;k++){
  const m=z.dirs.filter((v,i)=>parity(k&v)!==(1-i%2)).length;
  if(m<lo){lo=m;lin=k;}
 }
 const A=[],B=[],dir=z.dirs.slice();
 for(let i=0;i<dir.length;i++)if(parity(lin&dir[i])!==(1-i%2))(i%2?A:B).push(i);
 assert.equal(A.length,B.length);assert.equal(2*A.length,lo);
 for(let j=0;j<A.length;j++)[dir[A[j]],dir[B[j]]]=[dir[B[j]],dir[A[j]]];
 assert(dir.every((v,i)=>parity(lin&v)===(1-i%2)));
 return {d,poly,changed:lo,swaps:A.length,lin};
}
const palette=[[2,7],[3,13],[4,19],[4,25],[5,37],[6,67],[7,131],[8,285]].map(a=>best(...a));
assert.deepEqual(palette.map(a=>a.swaps),[0,0,2,2,5,12,26,56]);
console.log({affineOrder:c.p,atlas:c.dirs,repairs:perms,palette});
