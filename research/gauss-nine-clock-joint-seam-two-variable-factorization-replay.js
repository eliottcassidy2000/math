'use strict';
const assert=require('node:assert/strict');
const V=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push([i,j]);
function det(M){
 let sign=1n,prev=1n,n=M.length;M=M.map(r=>r.slice());
 for(let k=0;k<n-1;k++){
  const r=M.findIndex((l,i)=>i>=k&&l[k]!==0n);if(r===-1)return 0n;
  if(r!==k){[M[k],M[r]]=[M[r],M[k]];sign=-sign;}
  const piv=M[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)M[i][j]=(M[i][j]*piv-M[i][k]*M[k][j])/prev;prev=piv;
 }
 return sign*M[n-1][n-1];
}
for(let x=0n;x<=6n;x++)for(let y=0n;y<=6n;y++){
 const M=Array.from({length:15},()=>Array(15).fill(0n));
 for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(V[i].every(a=>!V[j].includes(a))){
  const S=V[i].concat(V[j]),w=(S.includes(0)?x:1n)*(S.includes(1)?y:1n);
  M[i][i]+=w;M[j][j]+=w;M[i][j]-=w;M[j][i]-=w;
 }
 const W=18n+30n*(x+y)+12n*(x*x+y*y)+65n*x*y+25n*x*y*(x+y)+8n*x*x*y*y;
 assert.equal(det(M.slice(1).map(r=>r.slice(1))),9n*x**5n*y**5n*(1n+x+y)*(x*y+2n*x+2n*y)**2n*W**3n);
}
console.log('49 independent matrix-tree cofactor fixtures passed');