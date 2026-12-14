"use strict";
const f=r=>Math.floor((r+Math.floor(r/2))/2);
const a=[1];while(a.at(-1)<1e12)a.push(Math.ceil(4*a.at(-1)/3));
let cases=0;
for(let C=2;C<=100;C++)for(let r=1;2*r<=C;r++)for(let m=r;m+r<=C;m++){
 const u=Array.from({length:r+1},(_,j)=>m-r+2*j);
 for(let z=-Math.floor(r/2);z<=Math.floor(r/2);z++){
  const v=[...new Set(u.map(x=>Math.abs(x-(m+z))))].sort((x,y)=>x-y);
  const expect=Math.floor((r+Math.abs(z))/2);
  if(v.length-1!==expect||v.some((x,j)=>j>0&&x-v[j-1]!==2))throw Error('width');
  cases++;
 }
}
for(let j=1;j<a.length;j++){
 if(f(a[j])!==a[j-1]||f(a[j]-1)>=a[j-1])throw Error('band');
}
const L=a.slice(0,-1);
console.log(JSON.stringify({cases,initial:L.slice(0,16),mean:L.reduce((s,x)=>s+1/x,0),meanTail:4/a.at(-1),tailPrefactor:L.slice(1).reduce((s,x)=>s*x/(x-1),1)}));
