'use strict';
const assert=require('node:assert/strict');
const dig=Array.from({length:10},(_,d)=>[1,d**3,d*(9-d)/2]);
const mod=(x,m)=>(x%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);

function egcd(a,b){if(!b)return [Math.abs(a),Math.sign(a),0];const [g,s,t]=egcd(b,mod(a,Math.abs(b)));const q=(a-mod(a,Math.abs(b)))/b;return [g,t,s-q*t];}
const faceStats=dig.map((A,i)=>{
 const B=dig[(i+1)%10], dx=B[1]-A[1],dy=B[2]-A[2],g=gcd(dx,dy),u=dx/g,v=dy/g;
 const [,a,b]=egcd(u,v);
 if(a*u+b*v!==1)throw Error("bezout");
 // Polygon is clockwise: use the right-hand inward normal (v,-u).
 const ht=z=>v*(z[1]-z[0]*A[1])-u*(z[2]-z[0]*A[2]);
 const tr=z=>a*(z[1]-z[0]*A[1])+b*(z[2]-z[0]*A[2]);
 const ws=[195,30901,1446],wc=[195,33170,1446];
 const cap=Math.min(ht(ws),ht(wc));
 const tab=Array.from({length:cap+1},()=>new Uint8Array(g));tab[0][0]=1;
 const shifts=dig.map(z=>[ht(z),mod(tr(z),g)]).filter(([h])=>h>0);
 let defects=0, rows=0, highest=-1;
 for(let h=0;h<=cap;h++){
  let c=0;
  for(let s=0;s<g;s++)if(tab[h][s]){
   c++;
   for(const [p,q] of shifts)if(h+p<=cap)tab[h+p][(s+q)%g]=1;
  }
  if(c<g){if(h===cap)throw Error("boundary at conductor");defects+=g-c;rows++;highest=h;}
 }
 return {i,g,cap,defects,rows,highest};
});

const area2=Math.abs(dig.reduce((s,z,i)=>{const y=dig[(i+1)%10];return s+z[1]*y[2]-z[2]*y[1];},0));
const B=faceStats.reduce((s,t)=>s+t.g,0),D=faceStats.reduce((s,t)=>s+t.defects,0);
assert.equal(area2,8796);assert.equal(B,798);assert.equal(D,39845);
assert.deepEqual(faceStats.map(t=>t.defects),[649,397,598,696,766,696,598,397,649,34399]);
console.log({faceStats,leading:area2/2,linear:B/2-D});

