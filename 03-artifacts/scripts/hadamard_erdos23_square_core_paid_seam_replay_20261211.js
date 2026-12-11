'use strict';
const assert=require('node:assert/strict');
const q=8/9;
function budget(a,u){
 const b1=1+(u<=2*a?u*u/4:a*u/2);
 const b2=(1+((4*a-1)/3)**2)/2+(u<=2*a?u*u/8:a*(u-a)/2);
 return Math.min(b1,b2);
}
for(let i=0;i<=600;i++)for(let j=0;j<=900;j++){
 const a=1+i/100,u=j/25;
 assert(budget(a,u)<=(4*a+1+q*u)**2/25+1e-12);
}
const n=10;
const pentagon=Array.from({length:5},(_,i)=>[i,(i+1)%5]);
let seed=314159;function rnd(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>4)%m;}
for(let test=0;test<400;test++){
 const E=pentagon.concat([[5,0],[5,2],[6,1],[6,3]]);
 const open=Array.from({length:n},()=>Array(n).fill(false));
 for(const [i,j] of E)open[i][j]=open[j][i]=true;
 for(let t=0;t<24;t++){
   const i=rnd(n),j=rnd(n);
   if(i===j||open[i][j]||open[i].some((x,k)=>x&&open[j][k]))continue;
   open[i][j]=open[j][i]=true;E.push([i,j]);
 }
 const w=E.map(()=>rnd(51)),T=w.reduce((a,b)=>a+b,0);
 let best=Infinity;
 for(let c=0;c<1<<(n-1);c++){
  let v=0;for(let k=0;k<E.length;k++){
   const [i,j]=E[k];if(((c>>i^c>>j)&1)===0)v+=w[k]**2;
  }
  best=Math.min(best,v);
 }
 assert(25*best<=T*T);
}
console.log('541501 scalar budget checks and 400 exact weighted square-core cuts');
