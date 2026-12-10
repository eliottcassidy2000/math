"use strict";
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
let words=0,plateaus=0,steps=0;
for(let c=4;c<=5;c++)for(const twisted of [false,true]){
 const p=[3,5,7,11,13].slice(0,c);
 const order=[...p.map((_,i)=>i).filter(i=>i%2===0),...p.map((_,i)=>i).filter(i=>i%2).reverse()];
 const m=p.reduce((a,b)=>a*b,twisted?2:1);
 let best=Infinity,near=Infinity,record=[];
 for(let bits=0;bits<(1<<c);bits++){
  function H(i,k){const j=order[i];return i+(Number(k%p[j]===0)^((bits>>i)&1)^(twisted?k%2:0));}
  let runs=0;const tax=Array(c).fill(0);
  for(let k=0;k<m;k++)for(let i=0;i<c;i++){
   const a=H(i,k),b=i+1<c?H(i+1,k):c+H(0,k+1),T=i+1;
   assert(a<=T&&T<=b,"touch at extremes");
   const base=Number(a<b),withPlateau=Number(a<T)+Number(T<b);
   assert(withPlateau-base===Number(a<T&&T<b),"exact plateau tax");
   runs+=base;tax[i]+=withPlateau-base;steps++;
  }
  words++;record.push({runs,tax});best=Math.min(best,runs);
 }
 for(const v of record)if(v.runs===best){
  v.tax.forEach(k=>{assert(k>0,"every idle gap costs");near=Math.min(near,k);plateaus++;});
 }
 const fr=twisted?(c%2===0):(c%2===1);
 const expect=twisted?
    m/4+(fr?-1:1)*m*(p[0]-2)*(p[1]-2)/(4*p[0]*p[1]):
    m/(p[c-2]*p[c-1]);
 assert(near===expect,"minimum plateau tax");
}
console.log(JSON.stringify({words,plateaus,steps}));
