"use strict";
const assert=require("node:assert/strict");
const pow3=[1n];for(let i=1;i<1500;i++)pow3.push(3n*pow3[i-1]);
let h=0,open=0;
for(let t=1;t<=1200;t++){
 const p=1n<<BigInt(58+t);
 const old=h;while(pow3[37+h]<p)h++;
 assert.equal(h-old===0 || h-old===1,true);
 // On jumps one can leave from the preceding minimum word by an even input.
 if(h>old){assert.equal(pow3[37+old]<p,true);open++;}
 assert.equal(pow3[37+h]>=p && pow3[37+h]<3n*p,true);
}
for(const [num,den] of [[3n,1n],[7n,2n],[4n,1n],[9n,2n]]){
 let h=0,choices=0,last=false,counts=[1n];
 for(let t=1;t<=1200;t++){
  const p=1n<<BigInt(58+t);
  while(pow3[37+h]<p)h++;
  const eligible=den*pow3[38+h]<num*p;
  assert.equal(eligible&&last,false);
  if(eligible)choices++;
  last=eligible;
  const newCounts=Array(t+1).fill(0n);
  for(const j of [h,h+1])if(j<=t&&den*pow3[37+j]<num*p){
   newCounts[j]=(counts[j]??0n)+(counts[j-1]??0n);
  }
  assert.equal(newCounts.reduce((a,b)=>a+b,0n),1n<<BigInt(choices));
  counts=newCounts;
 }
 console.log({B:String(num)+"/"+String(den),freeDetours:choices,depth:1200});
}
