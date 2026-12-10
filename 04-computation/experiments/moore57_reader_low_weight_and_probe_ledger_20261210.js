// Exact low-weight spectrum of the centered 3-subset reader on eight letters.
"use strict";
const p=1000003;
const req=(b,m)=>{if(!b)throw Error(m);};
const mod=x=>{const r=x%p;return r<0?r+p:r;};
for(let d=2;d*d<=p;d++)req(p%d!==0,"modulus is not prime");
function inverse(x){let y=1,z=p-2;while(z){if(z%2)y=mod(x*y);x=mod(x*x);z=Math.floor(z/2);}return y;}
function red(B,v){
 const u=v.map(mod);
 for(const [j,f] of B){const t=u[j];if(t)for(let k=j;k<u.length;k++)u[k]=mod(u[k]-t*f[k]);}
 return u;
}
function append(B,v){
 let u=red(B,v),i=u.findIndex(x=>x);
 if(i<0)return B;
 const z=inverse(u[i]);u=u.map(t=>mod(z*t));
 return [...B.map(([j,f])=>{const c=f[i];return [j,c?f.map((t,k)=>mod(t-c*u[k])):f];}),[i,u]].sort((a,b)=>a[0]-b[0]);
}
const inSpan=(B,v)=>red(B,v).every(x=>!x);
const key=B=>B.map(([j,x])=>x.join(",")).join(";");
function partitions(n,cap=n){
 if(!n)return [[]];
 let a=[];for(let k=Math.min(n,cap);k>=1;k--)for(const t of partitions(n-k,k))a.push([k,...t]);
 return a;
}
let classes=0,states=0,legal=0,threshold=0,peak=0;
const tops={};
for(const m of partitions(8).filter(m=>m[0]>=2)){
 if(m.length===1)continue;classes++;
 const c=m.flatMap((n,i)=>Array(n).fill(i)),triples=new Map();
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++){
  const v=Array(m.length).fill(0);v[c[i]]++;v[c[j]]++;v[c[k]]++;
  const s=v.join(",");if(!triples.has(s))triples.set(s,[v,0]);triples.get(s)[1]++;
 }
 const tests=[...triples.values()],equal=[];
 for(let i=0;i<m.length;i++)for(let j=i+1;j<m.length;j++){const e=Array(m.length).fill(0);e[i]=1;e[j]=-1;equal.push(e);}
 const Q=[append([],m)],seen=new Set([key(Q[0])]);let top=0;
 for(let j=0;j<Q.length;j++){
  const B=Q[j];states++;
  if(equal.some(v=>inSpan(B,v)))continue;
  legal++;
  let zeros=0;const add=[];
  for(const [v,w] of tests){
   if(inSpan(B,v))zeros+=w;
   else add.push(v);
  }
  if(zeros>top)top=zeros;
  if(zeros>=17){
   threshold++;
   req(m.length-B.length===1,"small support reader has dimension >1");
   req(zeros===18||zeros===20||(m.join(",")==="6,1,1"&&zeros===26&&inSpan(B,[1,0,0])),"unexpected support <=39");
   if(zeros===20)req((m.join(",")==="5,2,1"&&inSpan(B,[2,1,0])&&inSpan(B,[1,0,1]))
                   ||(m.join(",")==="4,2,2"&&inSpan(B,[1,0,0])),"unexpected weight-36 value type");
  }
  for(const v of add){
   const C=append(B,v),k=key(C);
   if(!seen.has(k)){seen.add(k);Q.push(C);}
  }
 }
 tops[m.join(",")]=top;peak=Math.max(peak,top);
}
let budgets=0,rails=0;
for(const [s,limit] of [[10,38],[11,36],[12,36],[13,30]]){
 const O=57-s,d=Math.ceil(56/(s-1));
 for(let M=30;M<=limit;M+=2){
  const U1=(M-2*(d-1))**2+4*(d-1), U2=8*M;
  req(8*M*(O-M/2)>Math.max(11*U1,26*U2)&&M>2*(s-1),"energy ledger");
  budgets++;
 }
}
for(const s of [55,56])for(let R=s===55?165:112;R<=200;R++){
 const m=s===55?6:4;
 const L=Math.ceil((8*s-2*R)/(8-m)), maxJ=Math.floor(2*R/s);
 for(let M=m;M<=Math.min(7,maxJ);M++){
  const d=Math.floor(M/2);
  let pairMax=M%2===0?2*d*(d-1):2*d*d-2;
  pairMax-=Math.ceil(M/2);
  req(L-d-1>Math.floor(pairMax/Math.ceil((M-3)/2)),"dense probe ledger");
  rails++;
 }
}
console.log(JSON.stringify({classes,states,legal,threshold,peak,tops,budgets,rails}));
