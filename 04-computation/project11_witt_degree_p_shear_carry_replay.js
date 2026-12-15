"use strict";
const assert=require("node:assert/strict");
let K;
const of=(...a)=>Array.from({length:K+1},(_,i)=>BigInt(a[i]??0));
const add=(a,b,c=1n)=>a.map((x,i)=>x+c*b[i]);
const mul=(a,b)=>a.map((_,i)=>{let y=0n;for(let j=0;j<=i;j++)y+=a[j]*b[i-j];return y;});
function pow(a,n){let s=of(1);while(n){if(n%2)s=mul(s,a);n=Math.floor(n/2);if(n)a=mul(a,a);}return s;}
function divide(a,N){return a.map(x=>{assert.equal(x%N,0n);return x/N;});}
const md=(x,p)=>(x%p+p)%p;
function inv(x,p){for(let y=1;y<p;y++)if(md(y*x,p)===1)return y;throw Error("zero divisor");}
function fromGhost(p,summands,d){
 const z=[];
 for(let j=0;j<=d;j++){
   let G=of(0);
   for(const row of summands)for(let i=0;i<=j;i++)G=add(G,pow(row[i]??of(0),p**(j-i)),BigInt(p)**BigInt(i));
   for(let i=0;i<j;i++)G=add(G,pow(z[i],p**(j-i)),-(BigInt(p)**BigInt(i)));
   z.push(divide(G,BigInt(p)**BigInt(j)));
 }
 return z;
}
let seed=9112;
const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;
let checks=0;
for(const p of [3,5,7,11,13]){
 K=p;
 for(let t=0;t<140;t++){
   const a=t%2?1:-1, heads=Array.from({length:1+rnd(4)},()=>rnd(13)-6),
         u=[heads[0],...Array.from({length:4},()=>rnd(11)-5)],
         S=heads.reduce((r,s)=>r+s,0);
   const rows=[[of(a)],u.map(h=>of(0,h)),...heads.slice(1).map(h=>[of(0,h)])];
   const z=fromGhost(p,rows,4);
   for(let j=1;j<=4;j++){
     for(let n=1;n<p;n++){
       // For p=13 and n=12, integer exponent may exceed Number precision; compute via BigInt instead.
       const exact=Number((BigInt(n===1?u[j]:0)-BigInt(a*((-1)**(n-1))*inv(n,p))*BigInt(S*a)**BigInt(n))%BigInt(p));
       assert.equal(md(Number(z[j][n]%BigInt(p)),p),md(exact,p));checks++;
     }
     let expect=0n;
     if(j===1)expect=(heads.reduce((s,h)=>s+BigInt(h)**BigInt(p),0n)-BigInt(S)**BigInt(p))/BigInt(p);
     else for(let i=1;i<p;i++)expect+=BigInt(inv(i,p))*BigInt(u[j-1])**BigInt(p-i)*BigInt(S)**BigInt(i);
     assert.equal(md(Number(z[j][p]%BigInt(p)),p),md(Number(expect%BigInt(p)),p));checks++;
   }
 }
}
console.log({checks});
