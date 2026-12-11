'use strict';
const assert=require('node:assert/strict');
const bill=(E, ds, bins, nTop, n0, ns, h) => {
 let vals=0; const ps=[];
 let C=n0;
 for(let i=0;i<ds.length;i++){
   const d=ds[i], a=E/d; let M=0,U=0;
   for(const [b,I] of bins) if(d%b===0){M+=I*Math.floor(b*h/E);U+=I*Math.floor(b*h/d);}
   const deficit=Math.max(0,ns[i]-U);
   C+=d*deficit;
   const slack=Math.max(0,U-ns[i]);
   const zeros=Math.min(M,Math.floor(slack/a));
   vals+=zeros; M-=zeros;
   if(M>0){
     const cut=d*(slack-zeros*a);
     if(cut>0){ps.push(E-cut);M--;}
   }
 }
 let K=nTop;
 for(const [b,I] of bins) if(!ds.some(d=>d%b===0))K-=I*Math.floor(b*h/E);
 K=Math.max(0,K-vals);
 ps.sort((a,b)=>a-b);
 for(const x of ps){if(K<=0)break;C+=x;K--;}
 return C+K*E;
};
function brute(E,ds,bins,nTop,n0,ns,h){
 const bb=[1,...bins.flatMap(([b,I])=>Array(I).fill(b))], cap=bb.map(b=>b*h);
 const list=[...Array(nTop).fill(E),...ds.flatMap((d,i)=>Array(ns[i]).fill(d)),...Array(n0).fill(1)], bad=new Set();
 function go(i){
   if(i===list.length)return true; const e=list[i], key=i+'|'+cap.join(',');
   if(bad.has(key))return false;
   for(let j=0;j<bb.length;j++) if(e%bb[j]===0&&cap[j]>=e){
     cap[j]-=e;if(go(i+1))return true;cap[j]+=e;
   }
   bad.add(key);return false;
 }
 return go(0);
}
let runs=0;
for(const [E,ds,types] of [[6,[2,3],[2,3,6]],[12,[3,4],[2,3,4,6,12]],[30,[2,3,5],[2,3,5,6,10,15,30]]]){
 for(let m=1;m<(1<<types.length);m++)for(let h=1;h<=8;h++)for(let R=0;R<81;R++){
  const bins=types.filter((_,i)=>m>>i&1).map(b=>[b,1]), nTop=R%3,n0=1+Math.floor(R/3)%3;
  const ns=ds.map((d,i)=>Math.floor(R/3**(i+2))%3);
  assert.equal(bill(E,ds,bins,nTop,n0,ns,h)<=h,brute(E,ds,bins,nTop,n0,ns,h));runs++;
 }
}
for(let t=1;t<=12;t++){
 let x=7**t,h=x/7;
 assert.equal(bill(6,[2,3],[[2,1],[3,2],[6,9]],(x-1)/3,1,[1,(x-1)/3],h),h);
 assert.ok(bill(6,[2,3],[[2,1],[3,2],[6,9]],(x-1)/3,1,[1,(x-1)/3],h-1)>h-1);
 x=3**t;h=x/3;
 assert.equal(bill(6,[2,3],[[2,1],[3,2],[6,9]],x-1,1,[(x-1)/2,2],h),h);
 assert.ok(bill(6,[2,3],[[2,1],[3,2],[6,9]],x-1,1,[(x-1)/2,2],h-1)>h-1);
}
console.log({runs,finiteFieldFamilyChecks:24});