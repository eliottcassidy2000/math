"use strict";
const assert=require("node:assert/strict");
function make(m){
 const A=Array.from({length:m+1},()=>Array(m+1).fill(0));
 const set=(i,j)=>{A[i][j]=1;A[j][i]=0;};
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)set(i,j);
 return [A,set];
}
function counts(A){
 const n=A.length,N=1<<n;
 const dp=(initial)=>{
  const p=new Uint32Array(N*n);
  for(const i of initial)p[(1<<i)*n+i]=1;
  for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(p[s*n+i])
   for(let j=0;j<n;j++)if(!(s&(1<<j))&&A[i][j])p[(s|1<<j)*n+j]+=p[s*n+i];
  return p.slice((N-1)*n);
 };
 return [dp(Array.from({length:n},(_,i)=>i)).reduce((a,b)=>a+b,0),dp([0]).reduce((a,b,i)=>a+b*A[i][0],0)];
}
function choose(w,g){
 const indices=[];
 for(let j=0;j<w.length;j++)if(w[j]<=g){indices.push(j);g-=w[j];}
 assert.equal(g,0);return indices;
}
function pathGain(g){
 const j=Math.floor(Math.log2(g+2))+1,m=j+2,[A,set]=make(m);
 const w=d=>d<3?2:2**(d-1);
 for(let i=0;i<m;i++)set(i,m);
 set(m,0);set(m,j);
 const extra=choose(Array.from({length:j-1},(_,i)=>w(j-i-1)),g+2-w(j));
 for(const i of extra)set(m,i+1);
 const before=counts(A);set(j,m);return [before,counts(A)];
}
function cycGain(g){
 const m=Math.ceil(Math.log2(g))+4,l=m-1,[A,set]=make(m);
 const weight=i=>i<2?1:2**(i-2);
 for(let i=0;i<m;i++)set(m,i);
 const order=Array.from({length:m-3},(_,i)=>m-3-i);
 for(const j of choose(order.map(weight),g))set(order[j],m);
 set(l,0);
 const before=counts(A);set(l,1);return [before,counts(A)];
}
for(let g=1;g<=180;g++){
 const [a,b]=pathGain(2*g),[c,d]=cycGain(g);
 assert.deepEqual([b[0]-a[0],a[1],b[1]],[2*g,1,1]);
 assert(c[1]>0);assert.equal(d[1]-c[1],g);
}
console.log("Verified 180 exact path gains with a unique cycle, and 180 cycle gains between strong tournaments.");
