"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=(a,p=7)=>(a%p+p)%p, Q=new Set([1,2,4]);
function check(d){
 const n=21, A=Array.from({length:n},()=>Array(n).fill(0)), t=[0,0,d];
 for(let i=0;i<3;i++)for(let x=0;x<7;x++)for(let y=0;y<7;y++){
  if(Q.has(mod(y-x)))A[7*i+x][7*i+y]=1;
  const a=7*i+x,b=7*((i+1)%3)+y;
  if(y===mod(x+t[i]))A[a][b]=1;else A[b][a]=1;
 }
 for(let i=0;i<n;i++){assert(A[i].reduce((a,b)=>a+b)===10,'regular');for(let j=0;j<n;j++)assert(A[i][j]+A[j][i]===+(i!==j),'tournament')}
 const trace=(k)=>{let S=A.map((_,i)=>A.map((_,j)=>+(i===j)));
 for(let h=0;h<k;h++)S=S.map(row=>A.map((_,j)=>row.reduce((a,v,i)=>a+v*A[i][j],0)));
 return S.reduce((a,r,i)=>a+r[i],0)/k};
 const lens=[], seen=new Set();
 for(let i=0;i<n;i++){if(seen.has(i))continue;let u=i,l=0;while(!seen.has(u)){seen.add(u);l++;const j=u/7|0;u=7*((j+1)%3)+mod(u%7+t[j]);}lens.push(l)}
 assert(trace(3)===385,'triangle total');
 assert(trace(4)===2772-21*(d?(Q.has(d)?1:-1):0),'fourth trace');
 return [d,lens,trace(3),trace(4)];
}
const q=[7,57].map(d=>Array.from({length:d-1},(_,i)=>i+1).filter(m=>(d-1)%m===0).map(m=>[m,d*(m-1),d*(m-1)%5===0]));
console.log(JSON.stringify({boards:Array.from({length:7},(_,d)=>check(d)),phaseRanks:q}));