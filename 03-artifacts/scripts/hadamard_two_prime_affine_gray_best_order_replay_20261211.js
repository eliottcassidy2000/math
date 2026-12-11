'use strict';
const assert=require('node:assert/strict');
function cost(r,p,q){
 const P=r.reduce((x,y)=>x*y,1), M=r.filter(x=>x===p*q).length;
 let i=0,j=0,base=0,saving=0,used=0,remain=P,match=false;
 const A=new Set(),B=new Set();
 for(let k=0;k<r.length;k++){
   const d=r[k],w=k===r.length-1?remain:remain-remain/d;
   const u=i+(d%p===0),v=j+(d%q===0);
   if(u!==i||v!==j){
      match=u>0&&v>0&&used<M&&!A.has(u)&&!B.has(v);
      if(match){A.add(u);B.add(v);used++;}
      i=u;j=v;
   }
   base+=w*((i>0)+(j>0));if(match)saving+=w;remain/=d;
 }
 return base-saving;
}
let n=0;
for(const [p,q] of [[2,3],[2,5],[3,5],[3,7],[5,11]]){
 const minima=new Map();
 function scan(r,a,b,c){
  if(r.length){const key=[a,b,c].join();minima.set(key,Math.min(minima.get(key)??Infinity,cost(r,p,q)));}
  if(r.length===8)return;
  scan(r.concat(p),a+1,b,c);scan(r.concat(q),a,b+1,c);scan(r.concat(p*q),a,b,c+1);
 }
 scan([],0,0,0);
 for(const [key,v] of minima){
   const [a,b,c]=key.split(',').map(Number),P=p**a*q**b*(p*q)**c;
   assert.equal(v,P+(a&&b?Math.min(p**a,q**b):0),key);
   if(a&&b)assert.equal(cost([...Array(a).fill(p),...Array(c).fill(p*q),...Array(b).fill(q)],p,q),P+q**b,key);
   n++;
 }
}
console.log(n+' inventories across five prime pairs, all orders through eight digits');
