"use strict";
const A=require("node:assert/strict");
function shape(p){
const d=p-2, mod=x=>(x%p+p)%p, inv=[];
for(let i=1;i<p;i++)for(let j=1;j<p;j++)if(i*j%p===1)inv[i]=j;
const res=[];
for(let s=0;s<=d;s++){
 let B=[1];for(let j=0;j<s;j++){let N=Array(B.length+1).fill(0);B.forEach((v,i)=>{N[i]=mod(N[i]+v);N[i+1]=mod(N[i+1]+v);});B=N;}
 let val=Array(p).fill(0);for(let n=1;n<=p;n++)val[n%p]=mod((B[n-1]||0)-(B[n-2]||0));
 let S=new Set(val),G=new Set(),crit=[];
 for(let a=0;a<p;a++){
  let f=0;for(let b=0;b<p;b++)if(a!==b)f=mod(f+val[b]*inv[mod(a-b)]);
  if(f)G.add(val[a]);else crit.push(a);
 }
 const sum=(A,B)=>new Set([...A].flatMap(a=>[...B].map(b=>mod(a+b))));
 let m=0,h=1,T=new Set([0]),U=G;
 while(T.size<p){m++;T=sum(T,S);}
 while(U.size<p&&h<=p){h++;U=sum(U,S);}
 res.push([s,S.size,G.size,m,h,crit]);
}
return res;
}
function h(a){const n=a.length,N=1<<n,all=N-1,T=new Uint32Array(N*n);
 for(let j=0;j<n;j++)T[(1<<j)*n+j]=1;
 for(let s=1;s<N;s++){let xs=s;while(xs){let x=xs&-xs;xs^=x;let j=31-Math.clz32(x),v=T[s*n+j],ys=a[j]&(all^s);if(v)while(ys){let y=ys&-ys;ys^=y;T[(s|y)*n+31-Math.clz32(y)]+=v;}}}
 return a.reduce((z,x,i)=>z+T[all*n+i],0);
}
function strong(a){let u=1,v=1;const A=(1<<a.length)-1;for(let t=0;t<a.length;t++)for(let i=0;i<a.length;i++){if(u>>i&1)u|=a[i];if(v>>i&1)v|=A^a[i]^(1<<i);}return u===A&&v===A;}

const witnesses={"49":[198,192,194,215,103,79,0,112],"63":[16,5,1,231,78,23,167,55],"343":[18,204,153,209,34,143,181,17]};

for (const [v,a] of Object.entries(witnesses))A.equal(h(a),Number(v));
const R=shape(59);
const bins={};for(const [s,im,reg,m,k,crit] of R){A.equal(m,k);(bins[k]??=[]).push(s);}
const seq=(a,b)=>Array.from({length:b-a+1},(_,i)=>a+i);
A.deepEqual(bins,{1:[56,57],2:seq(16,21).concat(seq(24,55)),3:seq(8,15).concat([22,23]),4:[7],5:[6],6:[5],10:[4],15:[3],29:[0,1,2]});
A.deepEqual(R[56].slice(1),[59,59,1,1,[]]);
A.deepEqual(R[57].slice(1),[59,59,1,1,[]]);
for(let p=5;p<100;p++){
 if(Array.from({length:p-2},(_,i)=>i+2).some(x=>p%x===0))continue;
 let mod=x=>(x%p+p)%p, sq=new Set(Array.from({length:p},(_,a)=>a*a%p));
 let f=new Set(),reg=new Set();for(let a=0;a<p;a++){
  let v=mod(2*a**3+a);f.add(v);if((6*a*a+1)%p)reg.add(v);
 }
 A.equal(f.size,(2*p+(sq.has(mod(-3))?1:-1))/3);A.equal(f.size,reg.size);
 const z=shape(p);A.equal(z.at(-1)[1],p);
 A.equal(z.at(-2)[1],p%4===3?p:(p+1)/2);
}
// Independent d=3,s=2 lattice count against octahedral numbers.
for(let n=1;n<=25;n++){let cnt=0;for(let a=1-n;a<n;a++)for(let b=1-n;b<n;b++)cnt+=Math.max(0,n-Math.abs(a)-Math.abs(b));A.equal(cnt,n*(2*n*n+1)/3);}
console.log({bins, witnesses});
