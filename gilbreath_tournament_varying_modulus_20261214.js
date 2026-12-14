"use strict";
const C=(n,k)=>{if(k<0||n<k)return 0n;let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;};
const a=[1n];
for(let k=1;k<=32;k++)a.push(a.reduce((v,c,j)=>v+C(k,j)*c,0n));
function weights(t,L){
 return Array.from({length:t},(_,k0)=>{const k=k0+1;return C(L+t,t-k)*(1n+a.slice(1,k).reduce((v,x,j)=>v+C(L+k,j+1)*x,0n));});
}
function reserve(ms,L){
 return weights(ms.length,L).reduce((v,w,i)=>v+w*BigInt(ms[i]),1n);
}
function recurrence(ms,L){
 const t=ms.length;if(!t)return 1n;
 return recurrence(ms.slice(1),L+1)+C(L+t,t-1)*(recurrence(ms.slice(1),0)+BigInt(ms[0]-1));
}
let check=0,state=81578;
for(let t=1;t<=12;t++)for(let L=0;L<=14;L++)for(let j=0;j<12;j++){
 const ms=Array.from({length:t},()=>1+((state=Math.imul(state,1664525)+1013904223|0)>>>16)%47);
 const w=weights(t,L); if(w.some((c,j)=>j>0&&c<=w[j-1])||reserve(ms,L)!==recurrence(ms,L))throw Error('recurrence');
 check++;
}
function predicted(c,ms){
 const t=ms.length;
 return c.every((x,j)=>BigInt(x)>=reserve(ms,c.length-1-j)+c.slice(j+1).reduce((a,y,i)=>a+C(t+i,t-1)*BigInt(y),0n));
}
const mem=new Map();
function independent(c,ms){
 if(c.some(x=>x<=0))return false;if(!ms.length)return true;
 const key=c.join(',')+'|'+ms.join(',');if(mem.has(key))return mem.get(key);
 const n=c.length,M=ms[0];
 for(let signs=0;signs<(1<<n);signs++)for(let q=0;q<M;q++){
  let success=false;
  for(let y=1;y<=30;y++){
   const u=new Array(n+1);u[n]=y;
   for(let j=n-1;j>=0;j--)u[j]=c[j]+((signs>>j)&1?1:-1)*u[j+1];
   if(u[0]%M===q&&independent(u,ms.slice(1))){success=true;break;}
  }
  if(!success){mem.set(key,false);return false;}
 }
 mem.set(key,true);return true;
}
let games=0;for(let t=1;t<=2;t++)for(let l=1;l<=3;l++)for(let j=0;j<60;j++){
 const ms=Array.from({length:t},()=>1+((state=Math.imul(state,1664525)+1013904223|0)>>>16)%3);
 const c=Array.from({length:l},()=>1+((state=Math.imul(state,1664525)+1013904223|0)>>>16)%22);
 if(predicted(c,ms)!==independent(c,ms))throw Error(JSON.stringify([c,ms]));
 games++;
}
console.log(JSON.stringify({check,games,example:[[2,5,7],[7,5,2]].map(ms=>[ms,String(reserve(ms,0))]),marginals:weights(3,0).map(String)}));
