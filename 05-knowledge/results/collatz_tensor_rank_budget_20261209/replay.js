"use strict";
const assert=(c,m)=>{if(!c)throw Error(m)};
const step=x=>x%2?(3*x+1)/2:x/2;
let rows=0,blocks=0;
const data=[];
for(let k=1;k<=14;k++){
 const N=2**k;
 let B=0,Z=new Set(),seen=new Set();
 for(let n=1;n<=N;n++){
  let x=n,s=0,w=0;
  for(let j=0;j<k;j++){const bit=x%2;s+=bit;w=2*w+bit;x=step(x)}
  assert(!seen.has(w),'parity bijection');seen.add(w);rows++;
  if(3**s>N/4)B++;
  else{assert(x<=N/2,'endpoint half');Z.add(x)}
 }
 data.push([k,B,Z.size]);
}
for(let k=1;k<=12;k++){
 const N=2**k;
 for(const a of [1,2,49,101,999,1000000]){
  const ranges=Array.from({length:k+1},()=>[]);
  for(let n=a;n<a+N;n++){
   let x=n,s=0;
   for(let j=0;j<k;j++){s+=x%2;x=step(x)}
   ranges[s].push(x);
  }
  for(let s=0;s<=k;s++)if(ranges[s].length){const Y=ranges[s];assert(Math.max(...Y)-Math.min(...Y)<2*(3**s),'fixed-weight endpoint interval');blocks++}
 }
}
console.log(JSON.stringify({rows,blocks,lastRows:data.slice(-4)}));