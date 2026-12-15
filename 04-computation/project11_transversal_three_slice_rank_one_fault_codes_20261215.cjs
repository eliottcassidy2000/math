'use strict';

function example(q){
 const add=(x,y)=>q===4?x^y:(x+y)%q;
 function mul(x,y){if(q!==4)return x*y%q;let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&4)x^=7;}return z;}
 const V=Array.from({length:q*q},(_,i)=>[i%q,Math.floor(i/q)]);
 const G=[...Array.from({length:q},(_,i)=>[1,i]),[0,1]], times=[0,1,2];
 function check(groups){
  const n=groups.reduce((s,x)=>s+x.length,0), m=groups.map(x=>G.map((_,i)=>x.filter(j=>i===j).length));
  let f=n,g=n;
  for(let i=0;i<3;i++){
   const j=(i+1)%3,k=(i+2)%3;
   f=Math.min(f,groups[j].length+groups[k].length-Math.max(...G.map((_,l)=>m[j][l]+m[k][l])));
  }
  for(let i=0;i<G.length;i++)for(let j=0;j<G.length;j++)for(let k=0;k<G.length;k++)
   if(i!==j&&i!==k&&j!==k)f=Math.min(f,n-m[0][i]-m[1][j]-m[2][k]);
  for(const d of V)for(const u of V.slice(1)){
   let z=0;for(let i=0;i<3;i++){
    let a=d.map((x,k)=>add(x,mul(times[i],u[k])));
    for(const j of groups[i])z+=+(add(mul(G[j][0],a[0]),mul(G[j][1],a[1]))!==0);
   }g=Math.min(g,z);
  }
  if(g!==f)throw Error(JSON.stringify({groups,q,g,f}));
  return g;
 }
 const banks=[[[0,1],[2],[3]],[[0,1],[0,1],[2]], q===4?[[0,1,2],[0,1],[2,3]]:[[0,1],[2,3],[4,5]]];
 const checks=banks.map(check);
 if(String(checks)!=="1,2,3")throw Error(checks);
 let seed=7;const rand=n=>(seed=(Math.imul(1664525,seed)+1013904223)>>>0)%n;
 for(let s=0;s<180;s++){const g=[[],[],[]];for(let j=0,n=3+rand(18);j<n;j++)g[rand(3)].push(rand(q+1));check(g);}
 return {q,checks,random:180};
}
const result=[4,5,7].map(example);

console.log(JSON.stringify(result));
