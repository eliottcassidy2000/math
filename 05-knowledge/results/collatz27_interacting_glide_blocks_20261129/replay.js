"use strict";
const assert=require("node:assert/strict");
function blocks(num,den,H=4800){
 let p=1n<<58n,v=3n**37n,a=1n,b=0n,old=null,out={};
 for(let t=1;t<=H;t++){
  p*=2n;const e=v<p;if(e)v*=3n;
  if(e)a+=b;else b+=a;
  if(den*3n*v>=num*p){
   if(old!==null){const k=(t-old)+":"+a;out[k]=(out[k]||0)+1;}
   old=t;b=0n;a=1n;
  }
 }
 return out;
}
const caps=[[9n,2n],[5n,1n],[6n,1n],[13n,2n],[27n,4n],[7n,1n],[243n,32n]];
for(const [x,y] of caps){
 const got=blocks(x,y);
 for(const key of Object.keys(got))assert.equal(["1:1","2:2","3:3","5:8","8:30"].includes(key),true);
 console.log(String(x)+"/"+String(y),got);
}
const seven=blocks(7n,1n);
assert.deepEqual(seven,{"3:3":584,"5:8":355,"8:30":159});
// Also check connectivity of the finite transfer graph between all allowed
// states at endpoints separated by L, for windows in the actual cylinder.
for(const [x,y,m] of [[4n,1n,1],[9n,1n,2],[15n,1n,2],[26n,1n,2],[27n,1n,3],[57n,1n,3],[80n,1n,3]]){
 const masks=[],bits=[];let p=1n<<58n,v=3n**37n;
 function top(){let k=0,q=v;while(y*q<x*p){k++;q*=3n;}return k-1;}
 masks.push(top());
 for(let i=0;i<350;i++){p*=2n;const odd=Number(v<p);if(odd)v*=3n;bits.push(odd);masks.push(top());}
 const L=6*(m+1);
 for(let i=0;i+L<=350;i++)for(let s=0;s<=masks[i];s++){
  let X=new Set([s]);for(let j=i;j<i+L;j++){
   const next=new Set();for(const r of X)for(const w of [r,r+1-2*bits[j]])if(w>=0&&w<=masks[j+1])next.add(w);
   X=next;
  }
  assert.equal(X.size,masks[i+L]+1);
 }
}
