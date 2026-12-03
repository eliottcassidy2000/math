'use strict';

const assert=(x,s)=>{if(!x)throw Error(s)};
const v=Array.from({length:5},(_,i)=>i),pairs=v.flatMap(i=>v.filter(j=>j>i).map(j=>[i,j]));
const mod=x=>((x%5)+5)%5;
function graph(n,f){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&f(i,j)));}
const pet=graph(10,(i,j)=>!pairs[i].some(k=>pairs[j].includes(k)));
const hs=graph(50,(u,v)=>{let a=u>=25,b=v>=25,i=Math.floor(u%25/5),j=Math.floor(v%25/5),x=u%5,y=v%5;if(a===b)return i===j&&(a?[2,3]:[1,4]).includes(mod(x-y));if(a)[i,j,x,y]=[j,i,y,x];return mod(y-x-i*j)===0;});
function close(G,u,v){if(G[u][v])return true;return G[u].some((z,k)=>z&&G[k][v]);}
function audit(A){
 const n=A.length, N=A.map(row=>row.flatMap((b,j)=>b?[j]:[])),d=N[0].length;
 let cnt=0;
 for(let u=0;u<n;u++)for(let m=1;m<(1<<d);m++){
  const leaves=N[u].filter((_,j)=>m&(1<<j));
  const B=A.map(row=>row.slice());for(const v of leaves)B[u][v]=B[v][u]=false;
  const missing=[];
  for(let j=0;j<n;j++)if(j!==u&&!close(B,u,j))missing.push(j);
  const expected=[...new Set(leaves.flatMap(v=>[v,...B[v].flatMap((b,j)=>b?[j]:[])]))].sort((a,b)=>a-b);
  assert(String(missing)===String(expected),"star recovery");
  const mark=N.map((L,j)=>{
   if(j===u)return [n,n+1,...L];
   if(leaves.includes(j))return [n,n+1,u,...L.filter(x=>x!==u)];
   return L;
  });
  const arrows=new Set();
  for(const C of mark){
   assert(C.length%2===1,"odd");
   for(let k=0;k<C.length;k++){const x=C[k],y=C[(k+1)%C.length];assert(!arrows.has(y+","+x),"orient");arrows.add(x+","+y);}
  }
  let edges=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const disj=!mark[i].some(x=>mark[j].includes(x));assert(disj===B[i][j],"pack graph");edges+=+disj;}
  assert(1+2*n+4*edges===1+2*n*(d+1)-4*leaves.length,"value");
  cnt++;
 }
 return {n,d,examples:cnt};
}
for(const A of [pet,hs])console.log(audit(A));
for(let m=1;m<=12;m++){const d=57,h=Math.floor(2*d*m/(d-2*m));console.log([m,h,h+2*m]);}
