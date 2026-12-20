#!/usr/bin/env node
"use strict";
const fs=require("node:fs"),path=require("node:path");
const offsets=[0];
for(const h of fs.readFileSync(path.join(__dirname,"gilbreath-cap-eleven-exact-all-prime-137-word.txt"),"utf8").trim().split(",").map(Number))offsets.push(offsets.at(-1)+2*h);
function signedJoin(offsets,H){
const M=614889782588491410n,N0=523335099538278551n,span=BigInt(offsets.at(-1)),shift=H+1n,limit=2n*H+1n;
const R0=M-N0-span;
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d);
const primes=Array.from({length:140},(_,i)=>i).filter(p=>p>=3&&prime(p));
const mod=(a,p)=>(a%p+p)%p;
function inv(a,p){let x=1n,y=0n,j=a;for(let b=p;a;){let q=b/a;[a,b]=[b%a,a];[x,y]=[y-q*x,x];}if(mod(j*y,p)!==1n)throw Error("inverse");return mod(y,p);}
const ledger=primes.map(p=>[p,Array.from({length:p},(_,j)=>j).filter(j=>offsets.every(a=>(a+j)%p))]);
if(span!==1826n||ledger.filter(([p])=>p<=47).some(([p,S])=>S.length!==1||Number(N0%BigInt(p))!==S[0]))throw Error("prefix");
const rules=ledger.filter(([p])=>p>47).map(([p,S])=>{const q=BigInt(p),u=inv(M%q,q);return[q,S.map(a=>mod((BigInt(a)-N0)*u+shift,q))];});
function prepare(rs){let P=1n;const steps=rs.map(([p,S])=>{const row=[p,S,P,inv(P%p,p)];P*=p;return row;});const count=rs.reduce((v,[p,S])=>v*S.length,1);
function walk(f){function rec(i,a){if(i===steps.length)return f(a);const [p,S,Q,u]=steps[i];for(const s of S)rec(i+1,a+Q*mod((s-a)*u,p));}rec(0,0n);}
return {P,count,walk};}
const L=prepare(rules.slice(0,9)), R=prepare(rules.slice(9,14)), A=L.P,B=R.P, b=Number(B),u=inv(A%B,B);
if(!Number.isSafeInteger(b)||limit>=A*B)throw Error("range");
const sorted=new Float64Array(R.count);let j=0;R.walk(r=>{sorted[j++]=Number(r*u%B);});sorted.sort();
function lb(x){let l=0,h=sorted.length;while(l<h){let m=(l+h)>>>1;if(sorted[m]<x)l=m+1;else h=m;}return l;}
const rest=rules.slice(14).sort((a,b)=>a[1].length/Number(a[0])-b[1].length/Number(b[0])).map(([p,S])=>{const ai=inv(A%p,p),pp=Number(p),v=new Uint8Array(pp);for(const s of S)v[Number(s*ai%p)]=1;return [pp,Number(ai),v,p];});
const primes2=Array.from({length:4000},(_,i)=>i).filter(p=>p>139&&prime(p));
const F=primes2.map(p=>{const a=new Int16Array(p).fill(-1);for(const d of offsets)a[(p-d%p)%p]=d;return[p,a];});
let candidates=0,counts=[0,0],hist=[{},{}],first=[null,null],failure=[],matched=0;
L.walk(a=>{
 if(a>limit)return;
 const delta=(limit-a)/A;if(delta>=B)throw Error("lift interval");
 const v=Number(a*u%B),end=v+Number(delta),read=rest.map(([p,h,q,u])=>[p,Number(a%u)*h%p,q]);
 function go(lo,hi){let from=lb(lo),to=lb(hi+1);candidates+=to-from;
 for(let i=from;i<to;i++){
  let d=sorted[i]-v;if(d<0)d+=b;
  let j=0;for(;j<read.length;j++){const [p,t,V]=read[j];let x=(d%p)+t;if(x>=p)x-=p;if(!V[x])break;}if(j<read.length)continue;
  const k=a+A*BigInt(d)-shift,n=N0+M*k,rev=k<0n?1:0,actual=rev?-n-span:n;matched++;counts[rev]++;
  if(actual!==(rev?R0+M*(-k-1n):N0+M*k))throw Error("reflection");
  if(first[rev]===null||actual<first[rev])first[rev]=actual;
  for(const [p,S] of ledger)if(!S.includes(Number(mod(n,BigInt(p)))))throw Error("wheel");
  let cert=null;for(const [p,V]of F){const q=BigInt(p),o=V[Number(mod(n,q))];if(o<0)continue;const val=rev?-(n+BigInt(o)):n+BigInt(o);if(val<=q||val%q)throw Error("factor");cert=p;break;}
  if(cert===null)failure.push([rev,String(actual)]);else hist[rev][cert]=(hist[rev][cert]??0)+1;
 }}
 if(end<b)go(v,end);else{go(v,b-1);go(0,end-b);}
});
return {range:String(H),A:String(A),B:String(B),sides:[L.count,R.count],candidates,matched,counts,first:first.map(String),hist,failure};
}
const q=BigInt(process.argv[2]??"10000000000000000000000");
const r=signedJoin(offsets,q);
if(r.failure.length)throw Error(JSON.stringify(r.failure));
if(q===10n**21n&&r.counts.join()!=="25759,25918")throw Error("baseline check");
console.log(JSON.stringify(r,null,2));