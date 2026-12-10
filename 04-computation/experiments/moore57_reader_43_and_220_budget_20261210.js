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
  if(zeros>=13){threshold++;req(m.length-B.length===1,"two independent reader words on at most 43 slots");}

  for(const v of add){
   const C=append(B,v),k=key(C);
   if(!seen.has(k)){seen.add(k);Q.push(C);}
  }
 }
 tops[m.join(",")]=top;peak=Math.max(peak,top);
}
function partitionsEven(n,cap,a=[],out=[]){
 if(n===0){out.push(a);return out;}
 for(let j=2;j<=Math.min(n,cap);j+=2)partitionsEven(n-j,j,[...a,j],out);
 return out;
}
const rows=[];
for(const [s,limit] of [[10,42],[11,40],[12,36],[13,32],[14,30]]){
 const O=57-s,d=Math.ceil(56/(s-1));let lists=0,saturated=0;
 for(let M=30;M<=limit;M+=2)for(let a=1;a<=3;a++)
 for(const arr of partitionsEven(M,[0,30,8,2][a])){
  if(arr.length<d||arr.length>s-1)continue;
  lists++;const U=arr.reduce((n,i)=>n+i*i,0),m=arr[0],L=O-(M-m)/2;
  if(8*Math.max(M*(O-M/2)+U/2,30*L)>15*a*U)continue;
  saturated++;
  req(a===1&&m-(M-30)>=16&&30-m+M-m-2<L,"unresolved large-table list");
 }
 rows.push([s,limit,lists,saturated]);
}
let railCases=0;
for(const s of [54,55,56]){
 const base=s===54?8:6;
 for(let R=0;R<=220;R++){
  const max=Math.floor(2*R/s),L=Math.ceil((10*s-2*R)/(10-base));
  for(let M=base;M<=max;M++){
   const d=Math.floor(M/2);
   let pairs=(M%2?2*d*d-2:2*d*(d-1))-Math.ceil(M/2);
   req(L-d-1>Math.floor(pairs/Math.ceil((M-4)/2)),"dense route budget");
   railCases++;
  }
 }
}
console.log(JSON.stringify({classes,states,legal,lowSupportLines:threshold,rows,railCases}));
