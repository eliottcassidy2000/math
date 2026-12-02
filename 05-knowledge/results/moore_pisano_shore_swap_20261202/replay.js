"use strict";
const assert=require("node:assert/strict");
const mod=x=>(x%5+5)%5;
const id=Array.from({length:50},(_,i)=>i);
const v=(s,h,x)=>25*s+5*mod(h)+mod(x);
const dec=i=>[Math.floor(i/25),Math.floor(i%25/5),i%5];
const comp=(a,b)=>b.map(x=>a[x]),pw=(a,n)=>n?comp(a,pw(a,n-1)):id;
const eq=(a,b)=>a.join()===b.join();
function edge(a,b){
 const [s,h,x]=dec(a),[t,i,y]=dec(b);
 if(s===t)return h===i&&[1+s,4-s].includes(mod(x-y));
 if(s===1)return edge(b,a);
 return mod(y-x-h*i)===0;
}
function build(swap,c,a,b,f,g,d){
 return id.map(j=>{const [s,h,x]=dec(j);
 if(swap)return s?v(0,b*h+g,c*x-b*f*h+d):v(1,a*h+f,c*x+a*g*h+d+f*g);
 return s?v(1,b*h+g,c*x+b*f*h+d):v(0,a*h+f,c*x-a*g*h+d-f*g);
 });
}
const r=build(true,2,1,3,0,0,0),s=build(false,1,2,3,0,0,0),u=comp(s,pw(r,2));
assert(eq(pw(s,2),pw(r,4)));assert(eq(comp(r,comp(s,pw(r,7))),pw(s,3)));
assert(eq(pw(u,2),id));assert(eq(comp(u,comp(r,u)),pw(r,5)));
const L=new Set();for(let i=0;i<8;i++)for(let j=0;j<2;j++)L.add(comp(pw(r,i),pw(u,j)).join());assert.equal(L.size,16);
let total=0;
for(const swap of [false,true])for(const c of swap?[2,3]:[1,4])for(let a=1;a<5;a++)for(let b=1;b<5;b++){
 if(mod(a*b-(swap?-c:c)))continue;
 for(let f=0;f<5;f++)for(let g=0;g<5;g++)for(let d=0;d<5;d++){
  const A=build(swap,c,a,b,f,g,d);total++;assert.equal(new Set(A).size,50);
  for(let j=0;j<50;j++)for(let k=0;k<j;k++)assert(edge(j,k)===edge(A[j],A[k]));
  if(swap){
   const fixed=n=>pw(A,n).filter((x,i)=>x===i);
   assert.equal(fixed(2).length,2);assert.equal(fixed(4).length,10);
   assert(eq(pw(A,8),id));
  }
 }
}
assert.equal(total,2000);
console.log("Verified the 2000 shore normalizer maps, modular 2-group relations, and fixed counts.");
