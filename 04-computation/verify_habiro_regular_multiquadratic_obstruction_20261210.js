#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
function rank(v){
 const rows=new Map();for(let x of v)while(x){
  const i=x.toString(2).length-1;
  if(rows.has(i))x^=rows.get(i);else{rows.set(i,x);break;}
 }
 return rows.size;
}
function rw(r,g,h){
 let z=0n,t=0;
 for(let i=0;i<r;i++)for(let j=i+1;j<r;j++,t++)
   if(((g>>i&1)*(h>>j&1))^((g>>j&1)*(h>>i&1)))z|=1n<<BigInt(t);
 return z;
}
function test(r,planes){
 const m=[];for(let i=0;i<r;i++)for(let j=i;j<r;j++)for(let k=j;k<r;k++)m.push([i,j,k]);
 const rows=[];
 for(let g=1;g<1<<r;g++){
   let z=0n;m.forEach(([i,j,k],q)=>{if((g>>i&1)&&(g>>j&1)&&(g>>k&1))z|=1n<<BigInt(q);});
   rows.push(z);
 }
 for(const [g,h] of planes){
  assert(g&&h&&g!==h);
  const rr=[0n,0n,0n,0n];
  m.forEach((a,q)=>{
   const tmp=[0,0,0,0];
   for(let mask=0;mask<8;mask++){
    let e=0,b=1;
    for(let k=0;k<3;k++){const t=mask>>k&1;e+=t;b&=(t?h:g)>>a[k]&1;}
    tmp[e]^=b;
   }
   for(let e=0;e<4;e++)if(tmp[e])rr[e]|=1n<<BigInt(q);
  });
  rows.push(...rr);
 }
 const kernel=m.length-rank(rows);
 const expected=r*(r-1)/2-rank(planes.map(([g,h])=>rw(r,g,h)));
 assert.equal(kernel,expected);return kernel;
}
let checks=0;
for(let r=1;r<=6;r++){
 const pairs=[];
 for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)pairs.push([1<<i,1<<j]);
 for(let i=0;i<=pairs.length;i++){test(r,pairs.slice(0,i));checks++;}
 for(let k=1;k<=12;k++){
  const p=[];for(let j=1;j<1<<r;j++){const b=(j*k+1)%((1<<r)-1)+1;if(j!==b)p.push([j,b]);}
  test(r,p.slice(0,k));checks++;
 }
}
const ps=[17,137,55897];
for(const p of ps){
 assert(p%8===1);
 for(let d=2;d*d<=p;d++)assert(p%d!==0);
 for(const q of ps)if(q!==p){
  let y=(q%p),e=(p-1)/2,a=1;
  for(;e;e>>=1){if(e&1)a=(a*y)%p;y=(y*y)%p;}
  assert.equal(a,1);
 }
}
console.log(JSON.stringify({finitePlaneProfiles:checks,cyclicOnlyRank3:test(3,[]),onePlaneRank3:test(3,[[1,2]]),arithmeticControl:ps}));
