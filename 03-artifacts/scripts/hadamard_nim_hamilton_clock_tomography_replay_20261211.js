'use strict';
const assert=require('node:assert/strict');
function scan(n,m){
 if(m===1)return Array.from({length:n},(_,i)=>[i]);
 return scan(n,m-1).flatMap((row,j)=>Array.from({length:n},(_,i)=>[j%2?n-1-i:i,...row]));
}
function mul(a,b,n,poly){
 let v=0;while(b){if(b&1)v^=a;b>>=1;a<<=1;if(a>>n)a^=poly;}return v;
}
for(const [n,m,poly] of [[2,1,7],[4,2,19],[4,3,19],[8,2,283]]){
 const C=scan(n,m),N=C.length, ops=(a,b)=>mul(a,b,n,poly);
 assert.equal(new Set(C.map(row=>row.join())).size,N);
 for(let i=0;i<N;i++){
  const d=C[i].map((x,j)=>(x-C[(i+1)%N][j]+n)%n).filter(Boolean);
  assert.equal(d.length,1);assert(d[0]===1||d[0]===n-1);
 }
 const z=C.map(row=>row.reduce((a,x)=>ops(a,1<<x),1));
 const A=z.map((_,i)=>z.map((_,j)=>z[(i+j)%N]));
 let rank=0;
 for(let k=0;k<N;k++){
  let j=k;while(j<N&&!A[j][k])j++;if(j===N)continue;
  [A[j],A[k]]=[A[k],A[j]];rank++;
  for(let i=k+1;i<N;i++)if(A[i][k]){
   const v=A[i][k],p=A[k][k];
   for(let t=k;t<N;t++)A[i][t]=ops(A[i][t],p)^ops(A[k][t],v);
  }
 }
 assert.equal(rank,N);
}
console.log('four exact cyclic observer ranks, with up to 64 cells over GF(256)');
