#!/usr/bin/env node
"use strict";
const fs=require("node:fs"), path=require("node:path");
const word=fs.readFileSync(path.join(__dirname,"gilbreath-cap-eleven-exact-all-prime-137-word.txt"),"utf8").trim().split(",").map(Number);
const z=[0];for(const h of word)z.push(z.at(-1)+2*h);
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d);
const ledger=Array.from({length:142},(_,i)=>i).filter(p=>p>2&&prime(p)).map(p=>[p,Array.from({length:p},(_,a)=>a).filter(a=>z.every(h=>(a+h)%p))]);
function heights(z,ledger,reverse,bound=1000000000000000000n){
 const M=614889782588491410n,base=reverse?91554683050211033n:523335099538278551n;
 const inv=(a,p)=>{let a0=a,x=1n,y=0n;for(let b=p;a;){let q=b/a;[a,b]=[b%a,a];[x,y]=[y-q*x,x];}if(norm(a0*y,p)!==1n)throw Error('inverse');return norm(y,p);};
 const norm=(a,p)=>(a%p+p)%p;
 const choices=ledger.filter(([p])=>p>47).map(([p,res])=>{
  const q=BigInt(p),u=inv(M%q,q);
  return [q,res.map(x=>norm(((reverse?-BigInt(x)-1826n:BigInt(x))-base)*u,q))];
 });
 function residues(rules){let P=1n,A=[0n];for(const [p,S]of rules){let u=inv(P%p,p),next=[];for(let a of A)for(let x of S)next.push(a+P*norm((x-a)*u,p));A=next;P*=p;}return [P,A];}
 const [A,L]=residues(choices.slice(0,8)),[B,R]=residues(choices.slice(8,13)),u=inv(A%B,B);
 const sorted=R.map(r=>Number(r*u%B)).sort((a,b)=>a-b);
 function lb(x){let a=0,b=sorted.length;while(a<b){const c=(a+b)>>1;if(sorted[c]<x)a=c+1;else b=c;}return a;}
 const rest=choices.slice(13).map(([p,S])=>[p,new Set(S.map(String))]);
 let candidates=0,pass=[];
 for(const a of L){if(a>bound)continue;const lim=(bound-a)/A,v=Number(a*u%B),b=Number(B),end=v+Number(lim);
  if(lim>=B)throw Error("bound exceeds one combined period");
  function go(left,right){
   const i0=lb(left),i1=lb(right+1);
   for(let i=i0;i<i1;i++){
    let d=sorted[i]-v;if(d<0)d+=b;
    const k=a+A*BigInt(d);candidates++;
    if(rest.every(([p,S])=>S.has(String(k%p))))pass.push(k);
   }
  }
  if(end<b)go(v,end);else{go(v,b-1);go(0,end-b);}
 }
 pass.sort((a,b)=>a<b?-1:a>b?1:0);
 return {bound:String(bound),sides:[L.length,R.length],combinedPeriod:String(A*B),candidates,pass:pass.map(k=>[String(k),String(base+M*k)])};
}
const primes=Array.from({length:192},(_,p)=>p).filter(p=>p>=149&&prime(p));
const out=[];
for(const rev of [false,true]){
 const r=heights(z,ledger,rev,100000000000000000000n);
 const offsets=rev?z.map(a=>1826-a).reverse():z,h={},failed=[];
 const F=primes.map(p=>{const v=new Int16Array(p).fill(-1);for(const a of offsets)v[(p-a%p)%p]=a;return [p,v];});
 for(const [j,k] of r.pass){
  const n=BigInt(k);if(n%2n!==1n||offsets.some(a=>ledger.some(([p])=>(n+BigInt(a))%BigInt(p)===0n)))throw Error("wheel");
  let found=false;for(const [p,v] of F){const a=v[Number(n%BigInt(p))];if(a>=0){if((n+BigInt(a))%BigInt(p)!==0n||n+BigInt(a)<=BigInt(p))throw Error("factor");h[p]=(h[p]??0)+1;found=true;break;}}
  if(!found)failed.push([j,k]);
 }
 out.push({rev,candidates:r.candidates,count:r.pass.length,first:r.pass[0],hist:h,failed});
}
if(out[0].count!==2531||out[1].count!==2608||out.some(v=>v.failed.length))throw Error(JSON.stringify(out));
const early=Array.from({length:220},(_,p)=>p).filter(p=>p>=3&&prime(p));
for(let i=0;early[i]<=139;i++){
 const first=early.slice(i+1,i+4).map((p,j)=>(p-early[i+j])/2).join(",");
 if(first===word.slice(0,3).join(",")||first===word.slice(-3).reverse().join(","))throw Error("early");
}
console.log(JSON.stringify(out,null,2));
