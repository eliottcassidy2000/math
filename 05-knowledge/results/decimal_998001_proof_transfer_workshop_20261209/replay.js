// node replay.js
'use strict';
const assert=require('node:assert/strict');

const dig=Array.from({length:10},(_,d)=>[1,d**3,d*(9-d)/2]);
const mod=(x,m)=>(x%m+m)%m;
const add=(a,b,k=1)=>a.map((v,i)=>v+k*b[i]);
const sub=(a,b)=>add(a,b,-1);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function opening(r,j,h){
 const [,x1,y1]=sub(dig[j],dig[r]),[,x2,y2]=sub(dig[h],dig[r]);
 const D0=x1*y2-x2*y1, sign=Math.sign(D0), D=Math.abs(D0);
 if(!D)throw Error("triangle");
 function coords(z){
  const [k,x,y]=sub(z,dig[r].map(a=>a*z[0]));
  const l=sign*(y2*x-x2*y), m=sign*(x1*y-y1*x);
  return [z[0]*D-l-m,l,m];
 }
 return {r,j,h,D,coords};
}
function tile(r,j,h,order=Array.from({length:10},(_,i)=>i)){
 const T=opening(r,j,h),{D,coords}=T;
 const walk=[[0,0,0]], records={}; 
 const key=x=>coords(x).slice(1).map(c=>mod(c,D)).join(',');
 records[key(walk[0])]={z:walk[0],from:null,d:null,key:key(walk[0])};
 for(const y of walk)for(const d of order){
  const w=add(y,dig[d]), id=key(w);
  if(records[id]===undefined){records[id]={z:w,from:key(y),d,key:id};walk.push(w);}
 }
 if(walk.length!==D)throw Error("lattice subgroup");
 const cap=[0,0,0];
 for(const y of walk)coords(y).forEach((z,i)=>cap[i]=Math.max(cap[i],Math.floor(z/D)));
 return {...T,cap,records,key};
}
function frame(r,order){
 const W=Array(10).fill(0), tiles=[];
 for(let i=1;i<=8;i++){
  const rows=[r,(r+i)%10,(r+i+1)%10],T=tile(...rows,order);
  rows.forEach((d,j)=>W[d]=Math.max(W[d],T.cap[j]));
  tiles.push(T);
 }
 const w=dig.reduce((v,g,i)=>add(v,g,W[i]),[0,0,0]);
 return {r,W,w,tiles};
}

const rows=[[0,1,9],[1,8,9],[1,2,8],[2,7,8],[2,6,7],[2,4,6],[2,3,4],[4,5,6]];
const expect=[[0,24,4],[7,18,3],[12,17,7],[14,11,16],[11,7,23],[20,2,28],[37,0,57],[40,0,32]];
const W=Array(10).fill(0), tiles=rows.map((L,i)=>{
 const T=tile(...L);assert.deepEqual(T.cap,expect[i]);
 L.forEach((d,k)=>W[d]=Math.max(W[d],T.cap[k]));return T;
});
const w=dig.reduce((v,g,i)=>add(v,g,W[i]),[0,0,0]);
assert.deepEqual(W,[0,24,37,0,57,0,32,23,18,4]);assert.deepEqual(w,[195,30901,1446]);
assert.equal(gcd(25,99),1);
function make(x){
 const y=sub(x,w),T=tiles.find(t=>t.coords(y).every(k=>k>=0));
 if(!T)return null;
 let rec=T.records[T.key(y)];
 const A=T.coords(sub(y,rec.z)).map(v=>{assert.equal(mod(v,T.D),0);return v/T.D;});
 const C=W.slice();[T.r,T.j,T.h].forEach((d,i)=>C[d]+=A[i]);
 while(rec.from!==null){C[rec.d]++;rec=T.records[rec.from];}
 assert(C.every(c=>c>=0));
 assert.deepEqual(dig.reduce((v,g,i)=>add(v,g,C[i]),[0,0,0]),x);
 return C;
}
let state=998001, rnd=n=>{state=(1664525*state+1013904223)>>>0;return state%n;};
for(let j=0;j<16000;j++){
 const T=tiles[rnd(8)], a=dig[T.r],b=dig[T.j],c=dig[T.h],N=1+rnd(600),x=rnd(1000),y=rnd(1000-x);
 const trial=Array.from({length:3},(_,i)=>Math.round(N*(((1000-x-y)*a[i]+x*b[i]+y*c[i])/1000)));
 if(iOutside(trial,T))continue;
 assert(make(add(w,trial)));
}
function iOutside(y,T){return T.coords(y).some(d=>d<0);}
function nested(B,e){
 let M=B-1,p=M**(e+1),old=M**(e-1),a=[];
 for(let x=1;;){a.push(Math.floor(B*x/p));x=B*x%p;if(x===1)break;}
 for(let r=1;r<M;r++){
  const act=new Map();const key=(x,y)=>x*B+y;
  a.forEach((x,i)=>{const z=key(x,a[(i+r*old)%a.length]);act.set(z,(act.get(z)||0)+1);});
  const h=Array(B).fill(0);
  for(let x=1;;){const q=Math.floor(B*x/(M**e));h[M-q]++;x=B*x%(M**e);if(x===1)break;}
  for(let u=0;u<B;u++){
   const w=Array.from({length:r},(_,j)=>h[(u+j+1)%B]).reduce((a,b)=>a+b,0);
   for(let v=0;v<B;v++){
    let x=0;if(v===(u+r)%B)x=old-h[u]-w;if(v===(u+r+1)%B)x=w;
    assert.equal(act.get(key(u,v))||0,x);
   }
  }
 }
}
for(const B of [4,6,10,16])for(let e=2;e<=3;e++)nested(B,e);
function window(B,L){
 const N=(B-1)**L,Z=B**L,Q=Z/B;let max=0;
 const hits=Array(Q).fill(0);
 for(let j=0;j<N;j++){
  const k=Math.floor(Z*(j+1/(B-1))/N);
  hits[Math.floor(k/B)]++;
 }
 for(const h of hits)max=Math.max(max,B-h);
 assert.equal(max,Math.ceil((Z-N)/Q));
}
for(const B of [4,6,10,16])for(let L=1;L<=4;L++)window(B,L);
console.log({conductor:w,digitCounts:W,residueIndices:tiles.map(x=>x.D),mixedFloorAndLapChecks:true});
