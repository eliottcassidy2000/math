'use strict';
const {row,I,R}=(()=>{
function fold(x){return x.slice(1).map((v,j)=>Math.abs(v-x[j]));}
function sieve(lo,hi){const b=new Uint8Array(hi-lo+1),P=[];for(let p=2;p*p<=hi;p++){let prime=true;for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break;}if(prime)for(let t=Math.max(p*p,Math.ceil(lo/p)*p);t<=hi;t+=p)b[t-lo]=1;}
for(let i=0;i<b.length;i++)if(!b[i])P.push(lo+i);return P;}
const p=sieve(191905000,191920000),q=p.indexOf(191913031);if(q<172||q+60>=p.length)throw Error("range");
let row=p.slice(q+36-172,q+69);for(let i=0;i<172;i++)row=fold(row);
const I=row.flatMap((x,i)=>x===0||x===4?[i]:[]),R=[];
function A(x){while(x.length>1)x=fold(x);return x[0]}
for(let m=0;m<2**I.length;m++){let a=row.slice();for(let j=0;j<I.length;j++)if(m>>j&1)a[I[j]]=4-a[I[j]];
 R.push(Array.from({length:17},(_,j)=>A(a.slice(j,j+17))));
}
return {row,I,R};
})();
const at=x=>I.indexOf(x-36), tr=[44,48,50].map(at);
const four=[[10,12,12,10],[6,8,8,6],[2,4,4,2],[2,0,0,2],[6,8,8,6],[2,4,4,2],[6,8,8,6],[2,4,4,2]];
for(let mask=0;mask<R.length;mask++) {
 const m=tr.reduce((s,i,j)=>s+((mask>>i&1)<<j),0);
 for(let j=0;j<17;j++){
  const want=j>=4&&j<=7?four[m][j-4]:R[0][j];
  if(R[mask][j]!==want)throw Error(JSON.stringify({mask,j,want,have:R[mask][j]}));
 }
}
const full=255, parity=x=>{let n=0;for(;x;x&=x-1)n^=1;return n;};
const qm=Array.from({length:8},(_,q)=>Array.from({length:8},(_,x)=>parity(q&x)<<x).reduce((a,b)=>a|b));
const caps=four.reduce((m,u,i)=>m+((u[0]>4)<<i),0),profiles={};
for(let i=0;i<8;i++)profiles[four[i]]=(profiles[four[i]]||0)+(1<<i);
function price(qs,parts){
 const good=m=>parts.some(p=>(p&m)===m);
 const memo=new Map();
 function go(d,a,b){
  if(!d)return good(a|b);
  if(good(a|b))return true;
  const key=[d,a,b].join(); if(memo.has(key))return memo.get(key);
  const z=qs.some(q=>[qm[q],qm[q]^full].every(p=>go(d-1,a&p,(b&p)|(a&(p^full)))));
  memo.set(key,z);return z;
 }
 for(let d=0;d<=9;d++)if(go(d,full,0))return d;throw Error("unexpected");
}
const named=[1,2,4],any=[1,2,3,4,5,6,7],part=[caps,caps^full],F=Object.values(profiles);
const counts=[price(named,part),price(any,part),price(named,F),price(any,F)];
if(String(counts)!=="5,5,7,6")throw Error(counts);
console.log(JSON.stringify({row,tests:R.length,first:36,last:52,four,counts},null,2));
