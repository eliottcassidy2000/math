"use strict";
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
function rotate(S,t,q){return S.map(x=>(x+t)%q).sort((a,b)=>a-b).join(",");}
function canon(S,q){return Array.from({length:q},(_,t)=>rotate(S,t,q)).sort()[0];}
function deck(S,q,k){
 const D=[],flag=Array.from({length:q},(_,x)=>S.includes(x)?1:0);
 for(let a=0;a<q;a++){
  if(k===2)D.push(S.reduce((v,x)=>v+flag[(x+a)%q],0));
  else for(let b=0;b<q;b++)
   D.push(S.reduce((v,x)=>v+flag[(x+a)%q]*flag[(x+b)%q],0));
 }
 return D.join(",");
}
let flags=0,classes=0;
for(const [q,h,p] of [[3,1,3],[9,3,3],[25,5,5]]){
 const F=new Map();
 for(let m=0;m<p**h;m++){
  let j=m;const S=[];for(let x=0;x<h;x++){S.push(x+h*(j%p));j=Math.floor(j/p);}
  const d=deck(S,q,3), c=canon(S,q);
  if(F.has(d))assert(F.get(d)===c,"third deck alias");else F.set(d,c);
  flags++;
 }
 classes+=F.size;
}
const q=25,S=[0,1,2,3,9],R=S.map(x=>(q-x)%q);
assert(canon(S,q)!==canon(R,q),"reflected flags not rotations");
assert(deck(S,q,2)===deck(R,q,2),"reflected flags same pair deck");
assert(deck(S,q,3)!==deck(R,q,3),"reflected flags different triple deck");
function avgQuad(S,q){
 const v=Array.from({length:q},(_,x)=>S.includes(x)?1:-1),out=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++){
  let s=0;
  for(let c=0;c<q;c++)for(let x=0;x<q;x++)
   s+=v[x]*v[(x+a)%q]*v[(x+b)%q]*v[(x+c)%q];
  out.push(s);
 }
 return out.join(",");
}
assert(avgQuad(S,q)!==avgQuad(R,q),"four-read mark separates");
console.log(JSON.stringify({flags,classes,reflectedWitness:S}));
