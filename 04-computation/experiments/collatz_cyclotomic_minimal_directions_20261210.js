#!/usr/bin/env node
'use strict';
const assert={equal:(a,b)=>{if(a!==b)throw Error(String(a)+' != '+String(b));}};
const divisors=n=>Array.from({length:n},(_,i)=>i+1).filter(k=>n%k===0);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const lcm=(a,b)=>a/gcd(a,b)*b;
const mod=(a,m)=>(a%m+m)%m;
function primePowers(n){
 const out=[];
 for(let p=2;p<=n;p++)if(n%p===0){
  let q=1;while(n%p===0){n/=p;q*=p;}
  out.push({p,q});
 }
 return out;
}
function divide(f,g) {
 let r=f.slice(), d=g.length-1, h=Array(Math.max(0,r.length-d)).fill(0n);
 for(let i=r.length-1;i>=d;i--){
  const a=r[i];if(a!==0n){h[i-d]=a;for(let j=0;j<=d;j++)r[i-d+j]-=a*g[j];}
 }
 return [h,r.slice(0,d)];
}
const phi=[null];
for(let n=1;n<=120;n++){
 let f=Array(n+1).fill(0n);f[0]=-1n;f[n]=1n;
 for(const d of divisors(n))if(d<n){
  let r;[f,r]=divide(f,phi[d]);assert.equal(true,r.every(x=>x===0n));
 }
 phi.push(f);
}
function missing(f,ds){
 let z=0;
 for(let i=0;i<ds.length;i++){
  const d=ds[i], r=Array(d).fill(0n);
  for(let j=0;j<f.length;j++)r[j%d]+=f[j];
  if(divide(r,phi[d])[1].some(x=>x!==0n))z|=1<<i;
 }
 return z;
}
function patterns(m) {
 const pps=primePowers(m),tw=m%4===2&&m>2;
 const base=pps.filter(x=>!tw||x.q!==2);
 const L=[];
 for(let v=0;v<(tw?1<<base.length:1);v++){
  const d=base.map(({q},i)=>(v>>i)&1?2*q:q);
  if(tw)d.unshift(2);
  const watch=v?d.filter(x=>x!==2):d.slice();
  L.push({d:d.slice().sort((a,b)=>a-b),watch,twists:v});
 }
 return L;
}
const key=a=>a.join(',');
let strings=0,pairs=0;
for(let m=2;m<=16;m++){
 const ds=divisors(m).slice(1),supports=new Set(),rows=new Int32Array(1<<m);
 for(let mask=0;mask<1<<m;mask++){
  const z=missing(Array.from({length:m},(_,j)=>BigInt((mask>>j)&1)),ds);
  supports.add(z);rows[mask]=z;strings++;
 }
 const merged=new Set([0]);for(const s of supports)for(const t of [...merged])merged.add(s|t);
 let best=Infinity,have=[];
 for(const s of merged){
  const D=ds.filter((d,i)=>(s>>i)&1), P=D.reduce(lcm,1), cost=D.reduce((z,d)=>z+phi[d].length-1,0);
  if(P!==m)continue;
  if(cost<best){best=cost;have=[];}
  if(cost===best)have.push(key(D));
 }
 const allowed=patterns(m);
 assert.equal(have.sort().join(';'),allowed.map(x=>key(x.d)).sort().join(';'));
 for(const {d,watch} of allowed)if(watch.length>1){
  const ids=watch.map(q=>ds.indexOf(q)), ok=d.reduce((a,q)=>a|(1<<ds.indexOf(q)),0);
  const cells=ids.map(()=>[]);
  for(let mask=1;mask+1<(1<<m);mask++)if(!(rows[mask]&~ok)){
   const found=ids.map((p,j)=>((rows[mask]>>p)&1)?j:-1).filter(j=>j>=0);
   assert.equal(found.length<=1,true);
   if(found.length)cells[found[0]].push(mask);
  }
  for(let i=0;i<cells.length;i++)for(let j=i+1;j<cells.length;j++){
   for(const a of cells[i])for(const b of cells[j]){assert.equal((a&b)!==0,true);pairs++;}
  }
 }
}
function build(m,d,watch,A,B){
 const ds=divisors(m).slice(1),height=[];
 const lookupQ=new Map(primePowers(m).map(({q,p})=>[q,p]));
 for(let k=0;k<m;k++)for(let x=0;x<A;x++){
  if(x>=watch.length){height.push(k*B+watch.length);continue;}
  const raw=watch[x], twisted=m%4===2&&raw>2&&raw%2===0, q=twisted?raw/2:raw,p=lookupQ.get(q);
  let u=k%q<q/p?1:0;if(twisted)u^=k&1;
  height.push(k*B+x+u);
 }
 height.push(m*B+height[0]);
 const ax=Array.from({length:B},(_,i)=>i).find(i=>mod(A*i-1,B)===0), ay=(1-A*ax)/B;
 if(!Number.isInteger(ay))throw Error("bad Bezout basis");
 const U=new Map(),V=new Map(),S=new Map();
 function add(W,x,y,v){
  const h=B*x-A*y,j=mod(ax*x+ay*y,m);
  if(!W.has(h))W.set(h,Array(m).fill(0n));W.get(h)[j]+=v;
  if(W!==S)assert.equal(W.get(h)[j],1n);
 }
 for(let x=0;x<m*A;x++){
  const y=height[x];assert.equal(y<=height[x+1],true);
  add(U,x,y,1n);add(S,x,y,1n);add(S,x+1,y,-1n);
  for(let z=y;z<height[x+1];z++)add(V,x+1,z,1n);
 }
 const runs=height.slice(0,-1).reduce((n,y,x)=>n+(height[x+1]>y?1:0),0);
 if(A===1&&B===1&&m>2&&m%4===2&&watch.length===1)assert.equal(runs,m/2+2);
 for(const W of [U,V,S]){
  const mask=[...W.values()].reduce((a,f)=>a|missing(f,ds),0);
  assert.equal(key(ds.filter((q,i)=>(mask>>i)&1)),key(d));
 }
}
let words=0, mx={};
for(let m=2;m<=120;m++){
 let C=Infinity;
 for(const {d,watch} of patterns(m)){
  const c=watch.length,t=c===1?1:c+1;
  C=Math.min(C,c);build(m,d,watch,c,t);words++;
  build(m,d,watch,t,c);words++;
  build(m,d,watch,c+2,c+3);words++;
 }
 if([2,6,12,18,30,60,90,105,120].includes(m))mx[m]=m*(C===1?2:2*C+1);
}
console.log(JSON.stringify({strings,incompatiblePacketPairs:pairs,words,minimalExpandedLengths:mx}));
