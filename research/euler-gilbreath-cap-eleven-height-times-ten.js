#!/usr/bin/env node
"use strict";
// Standalone replay. Based on c9c6b661b5a93a1f40d06433bb048ff994da3e31.
// Mod-p tests on join indices use integers below 2^53; CRT and height use BigInt.
const z=[0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826];
function replay(z,bound){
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
 const rest=choices.slice(13).map(([p,S])=>{let P=Number(p), v=new Uint8Array(P);for(const s of S)v[Number(s)]=1;return [P,Number(A%p),v,p]});
 let candidates=0,pass=[];
 for(const a of L){if(a>bound)continue;const lim=(bound-a)/A,v=Number(a*u%B),b=Number(B),end=v+Number(lim);
  if(lim>=B)throw Error("bound exceeds one combined period");
  const read=rest.map(([p,c,v,q])=>[p,c,v,Number(a%q)]);
  function go(left,right){
   const i0=lb(left),i1=lb(right+1);
   for(let i=i0;i<i1;i++){
    let d=sorted[i]-v;if(d<0)d+=b;
    candidates++; let j=0;for(;j<read.length;j++){const [p,c,v,t]=read[j];if(!v[(t+c*(d%p))%p])break;}if(j===read.length)pass.push(a+A*BigInt(d));
   }
  }
  if(end<b)go(v,end);else{go(v,b-1);go(0,end-b);}
 }
 pass.sort((a,b)=>a<b?-1:a>b?1:0);
 return {bound:String(bound),sides:[L.length,R.length],combinedPeriod:String(A*B),candidates,pass:pass.map(k=>[String(k),String(base+M*k)])};
}
const primes=Array.from({length:2001},(_,p)=>p).filter(p=>p>=149&&prime(p));
const out=[];
for(const rev of [false,true]){
 const r=heights(z,ledger,rev,BigInt(bound));
 const offsets=rev?z.map(a=>1826-a).reverse():z,h={},failed=[];
 const F=primes.map(p=>{const v=new Int16Array(p).fill(-1);for(const a of offsets)v[(p-a%p)%p]=a;return [p,v];});
 for(const [j,k] of r.pass){
  const n=BigInt(k);if(n%2n!==1n||ledger.some(([p])=>{const a=Number(n%BigInt(p));return offsets.some(x=>(x+a)%p===0)}))throw Error("wheel");
  let found=false;for(const [p,v] of F){const a=v[Number(n%BigInt(p))];if(a>=0){if((n+BigInt(a))%BigInt(p)!==0n||n+BigInt(a)<=BigInt(p))throw Error("factor");h[p]=(h[p]??0)+1;found=true;break;}}
  if(!found)failed.push([j,k]);
 }
 out.push({rev,candidates:r.candidates,count:r.pass.length,first:r.pass[0],hist:h,failed});
}
return out;
}
const out=replay(z,"1000000000000000000000");
if(out[0].count!==25759 || out[1].count!==25918 || out.some(x=>x.failed.length) || out[0].hist[229]!==1 || out[1].hist[197]!==1) throw Error(JSON.stringify(out));
console.log(JSON.stringify(out,null,2));
