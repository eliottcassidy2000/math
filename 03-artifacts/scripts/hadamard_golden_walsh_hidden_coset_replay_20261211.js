'use strict';
const assert=require('node:assert/strict');
let z=193842;function rand(){z=(Math.imul(1664525,z)+1013904223)>>>0;return (z+0.5)/4294967296;}
for(const [M,g] of [[8,1],[8,2],[16,2],[16,4],[16,8]]){
 let sum=0,n=200000;
 for(let draw=0;draw<n;draw++){
  const min=Array(2*g).fill(Infinity);let total=0;
  for(let i=0;i<M;i++){
   const w=-Math.log(rand());total+=w;
   min[i%(2*g)]=Math.min(min[i%(2*g)],w);
  }
  for(let i=0;i<g;i++){
   const width=M*(min[i]+min[i+g])/total;
   sum+=width*width/(12*g*g);
  }
 }
 const rate=sum/n, exact=2*g/(M*(M+1));
 assert(Math.abs(rate-exact)/exact<0.012,[M,g,rate,exact]);
 console.log(M+' cells, '+g+' hidden coset entries: '+rate+' vs '+exact);
}
