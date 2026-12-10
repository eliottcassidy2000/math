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
const tops={},rankTwo={};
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
  if(zeros>=12){
   threshold++;
   const dim=m.length-B.length;
   req(dim<=2,"three-dimensional reader on 44 slots");
   if(dim===2){
    req(zeros===12,"two-dimensional reader below support 44");
    let type=m.join(",");
    rankTwo[type]=(rankTwo[type]??0)+1;
    if(type==="4,2,1,1"){
     req(inSpan(B,[2,1,0,0])&&inSpan(B,[0,0,1,1]),"first plane");
    }else if(type==="3,2,2,1"){
     req(inSpan(B,[1,0,0,1])&&inSpan(B,[0,1,1,-1]),"second plane");
    }else if(type==="4,1,1,1,1"){
     req(inSpan(B,[1,0,0,0,0]),"third plane");
     let good=false;
     for(let j=2;j<=4;j++){
      const x=Array(5).fill(0),y=Array(5).fill(0);
      x[1]=x[j]=1;for(let k=2;k<=4;k++)if(k!==j)y[k]=1;
      if(inSpan(B,x)&&inSpan(B,y))good=true;
     }
     req(good,"third plane opposite pairs");
    }else throw Error("wrong rank-two multiplicities");
   }
  }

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
let rankOneLists=0;
for(const [s,M] of [[10,44],[13,34]]){
 const O=57-s,d=Math.ceil(56/(s-1));
 for(let a=1;a<=3;a++)for(const arr of partitionsEven(M,[0,30,8,2][a])){
  if(arr.length<d||arr.length>s-1)continue;
  const U=arr.reduce((n,i)=>n+i*i,0),m=arr[0],L=O-(M-m)/2;
  if(8*Math.max(M*(O-M/2)+U/2,30*L)>15*a*U)continue;
  rankOneLists++;
  req(a===1&&M+30-2*m<30&&M+28-2*m<O,"rank-one list");
 }
}
function perms(a){return a.length===1?[a]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[x,...t]));}
let one=new Map();
for(let p of perms([0,1,2,3])){
 let A=0,B=0,D=0,E=0,F=0;
 for(let x=0;x<4;x++){let y=p[x],a=x>>1,b=x&1,aa=y>>1,bb=y&1; A+=a^aa;B+=b^bb;D+=(a^aa)&(b^bb);E+=a*(bb-b);F+=b*(aa-a);}
 one.set([A,B,D,E,F].join(),[A,B,D,E,F]);
}
let cfg=new Map([["0,0,0,0,0",[0,0,0,0,0]]]);
for(let k=0;k<4;k++){
 const q=new Map();for(const x of cfg.values())for(const y of one.values()){const z=x.map((t,i)=>t+y[i]);if(z[2]<=16)q.set(z.join(),z);}
 cfg=q;
}
let banks=new Map();
for(const [a,b,d,e,f] of cfg.values())for(let i=0;i<=7;i++)for(let j=0;j<=7;j++){
 const A=a+2*i,B=b+2*j;if(A+B-d<2)continue;
 const z=[A,B,d].join(), val=11*(A*A+B*B)+60*(e*e+f*f);
 if(!banks.has(z)||banks.get(z)[3]<val)banks.set(z,[A,B,d,val]);
}
const L=[...banks.values()], W=31*31*17, factor=[31*17,17,1];
const extrema={};let dp=new Int32Array(W).fill(-1);dp[0]=0;
for(let k=1;k<=9;k++){
 const q=new Int32Array(W).fill(-1);
 for(let a=0;a<=30;a+=2)for(let b=0;b<=30;b+=2)for(let d=0;d<=Math.min(16,a,b);d++){
  const pos=a*factor[0]+b*factor[1]+d;
  if(dp[pos]<0)continue;
  for(const [A,B,D,V] of L)if(a+A<=30&&b+B<=30&&d+D<=16){
   const v=pos+A*factor[0]+B*factor[1]+D;
   if(q[v]<dp[pos]+V)q[v]=dp[pos]+V;
  }
 }
 dp=q;if(k>=7){const x=dp[30*factor[0]+30*factor[1]+16];req(x>=0&&x<8*1920,"rank-two DP budget");extrema[k]=x/8;}
}
console.log(JSON.stringify({classes,states,rankTwo,rankOneLists,oneFiberTypes:one.size,fourFiberTypes:cfg.size,tableTypes:L.length,extrema}));