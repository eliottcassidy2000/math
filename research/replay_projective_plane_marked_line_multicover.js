"use strict";
const check=x=>{if(!x)throw Error("incidence certificate")};
function pg(q){
 const pts=[],rows=[];
 for(let x=0;x<q;x++)for(let y=0;y<q;y++)pts.push([1,x,y]);
 for(let y=0;y<q;y++)pts.push([0,1,y]);pts.push([0,0,1]);
 for(const p of pts)rows.push(pts.map(a=>+(a.reduce((s,x,i)=>s+x*p[i],0)%q===0)));
 return rows;
}
for(const q of [2,3,5,7,11,13]){
 const A=pg(q),v=q*q+q+1,k=q+1;
 check(A.length===v);
 for(let i=0;i<v;i++)for(let j=0;j<v;j++)
  check(A[i].reduce((s,x,p)=>s+x*A[j][p],0)===(i===j?k:1));
 for(let d=1;d<=3*k;d++)for(let m=0;m<=5*q;m++){
  const n=Math.floor(d/k),r=d%k,N=v*n+k*r+m,j=Math.min(n,Math.floor(m/q)),u=m-q*j;
  const first=A.findIndex(row=>row[0]);
  const bank=A.map((row,i)=>n-j+(r+k*j)*row[0]+(i===first?u:0));
  const g=A.map((_,p)=>A.reduce((s,row,i)=>s+row[p]*bank[i],0));
  check(bank.reduce((a,b)=>a+b,0)===N);
  check(g.slice(1).every(x=>x>=d));check(g[0]===N-q*q*Math.max(0,n-Math.floor(m/q)));
 }
}
