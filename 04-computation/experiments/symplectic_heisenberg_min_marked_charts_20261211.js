// node symplectic_heisenberg_min_marked_charts_20261211.js
'use strict';
const p=3,g=2,h=2*g,n=p**(h+1),inv2=2,mm=x=>(x%p+p)%p;
const A=Array.from({length:n},(_,a)=>Array.from({length:h+1},()=>{let x=a%p;a=(a-x)/p;return x;}));
function ix(v){let j=0;for(let i=h;i>=0;i--)j=p*j+mm(v[i]);return j;}
function mul(x,y){
 const z=x.map((a,i)=>a+y[i]);
 for(let i=0;i<g;i++)z[h]+=inv2*(x[2*i]*y[2*i+1]-x[2*i+1]*y[2*i]);
 return ix(z);
}
function ranker(){const B=Array(n);let rank=0;return {get:()=>rank,add(a){for(let i=0;i<n;i++)if(a[i]){
 if(B[i]){const z=a[i];for(let j=i;j<n;j++)a[j]=(a[j]+9-z*B[i][j])%3;}
 else{if(a[i]===2)for(let j=i;j<n;j++)a[j]=a[j]*2%3;B[i]=a;rank++;return;}
}}};}
const D=A.filter(v=>v.find(x=>x)===1),move=Array.from({length:h},(_,i)=>A[p**i]);
function chart(v,r,cb){const seen=new Uint8Array(n);for(const base of A){
 if(seen[ix(base)])continue;
 const L=Array.from({length:p},(_,t)=>mul(base,v.map(x=>t*x)));L.forEach(j=>seen[j]=1);
 for(let j=0;j<=r;j++)cb(L,j);
}}
function row(L,j,w){const a=new Uint8Array(n);for(let t=0;t<p;t++){
 const e=L[t],b=(t**j)%p;
 if(w){a[e]=(a[e]+p-b)%p;const f=mul(w,A[e]);a[f]=(a[f]+b)%p;}else a[e]=b;
}return a;}
const data=[];
for(let r=0;r<p;r++){
 const k=p-1-r, I=ranker(), B=ranker();
 for(const v of D)chart(v,r,(l,j)=>{for(const w of move)I.add(row(l,j,w));});
 const ambient=I.get();
 for(const v of D)I.add(row(Array.from({length:p},(_,t)=>ix(v.map(x=>t*x))),r));
 const bank=A.filter(v=>v[h]===0&&v[h-1]===1&&v.slice(0,h-1).reduce((a,b)=>a+b,0)<=k);
 for(const v of bank)chart(v,r,(l,j)=>B.add(row(l,j)));
 if(I.get()!==B.get()||I.get()-ambient!==bank.length)throw Error([p,g,r,I.get(),B.get(),ambient,bank.length]);
 data.push([r,I.get(),I.get()-ambient]);
}
console.log(data);
