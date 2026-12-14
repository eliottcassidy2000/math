"use strict";
function fold(l,u,e){return [e<=l?l-e:e>=u?e-u:0,Math.max(Math.abs(e-l),Math.abs(e-u))];}
let checks=0,error=0;
for(let C=1;C<=96;C++){
 const W=Math.ceil(C/2),m=C-W,Z=C%2?[0,W]:[0],s=Z.length;
 const H=Array.from({length:m},(_,i)=>W+i+1),L=Array.from({length:m},(_,i)=>i+1);
 const starts=[...H,...Z];
 function isH(e){return e>W;}
 for(let cap=1;cap<=C;cap++){
  const cut=Array.from({length:C+1},(_,e)=>e).find(e=>Array.from({length:C-cap+1},(_,lo)=>lo).every(lo=>lo<e&&e<lo+cap));
  if((cut!==undefined)!==(cap>W))throw Error('upper');
 }
 for(const e of starts){
  const [a,b]=fold(0,W,e);if(b-a!==W)throw Error('start');
  if(isH(e)){const [c,d]=fold(a,b,e-W);if(c!==0||d!==W)throw Error('pair');}
  else if(a!==0||b!==W)throw Error('singleton');
 }
 for(const e of H.concat(L,Z)){
  let prob=Array(C+1).fill(0);prob[e]=1;
  for(let t=1;t<=20;t++){
   const next=Array(C+1).fill(0);
   for(let j=0;j<=C;j++){
    if(isH(j))next[j-W]+=prob[j];
    else for(const i of starts)next[i]+=prob[j]/starts.length;
   }
   prob=next;
   if(t>=2){
    const tv=prob.reduce((z,x)=>z+Math.abs(x-1/(C+1)),0)/2;
    const target=Math.abs((isH(e)?1:0)-m/(2*m+s))*(m/(m+s))**(t-1);
    error=Math.max(error,Math.abs(tv-target));if(Math.abs(tv-target)>1e-11)throw Error('TV');
    checks++;
   }
  }
 }
}
console.log(JSON.stringify({checks,error}));
