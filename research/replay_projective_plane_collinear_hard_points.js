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

for(const q of [2,3,5,7]){
 const A=pg(q),v=A.length,k=q+1, line=0;
 const pts=A[line].flatMap((v,i)=>v?[i]:[]);
 for(let h=1;h<=k;h++)for(let d=1;d<=3*k;d++)for(let m=0;m<5*q;m++){
  const hard=pts.slice(0,h),n=Math.floor(d/k),r=d%k,t=Math.min(n,Math.floor(m/q)),D=r+k*t,u=m-q*t;
  const nbank=A.map((row,i)=>n-t+(i===line?u:0));
  for(let s=0;s<D;s++){const p=hard[s%h];A.forEach((row,i)=>nbank[i]+=row[p]);}
  const g=A.map((_,p)=>A.reduce((z,row,i)=>z+row[p]*nbank[i],0));
  check(nbank.reduce((a,b)=>a+b,0)===v*n+k*r+m);
  check(Math.min(...g)>=d);
  check(Math.min(...hard.map(p=>g[p]))===d+u+q*Math.floor(D/h));
 }
}
{
 const A=pg(2),v=A.length;
 const C=A[0].flatMap((b,i)=>b?[i]:[]), U=[0,1,2];
 let j=0;while(A.some(row=>U.every(p=>row[p])))U[2]=++j+2;
 const M=new Map(), z=Array(v).fill(0);
 function brute(i,N){
  if(i<v-1){for(let a=0;a<=N;a++){z[i]=a;brute(i+1,N-a);}return;}
  z[i]=N;const g=A.map((_,p)=>A.reduce((s,row,l)=>s+row[p]*z[l],0));
  if(Math.min(...g)<2)return;
  for(const H of [C,U]){const k=H.join(),x=Math.min(...H.map(p=>g[p]));M.set(k,Math.max(M.get(k)||0,x));}
 }
 brute(0,6);check(M.get(C.join())===2&&M.get(U.join())===3);
}
