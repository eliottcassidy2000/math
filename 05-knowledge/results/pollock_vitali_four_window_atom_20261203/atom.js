"use strict";
const A=require("node:assert/strict");
const O=x=>x*(2*x*x+1)/3;
function stats(T){
 const d=T.map(row=>row.reduce((u,v)=>u+v,0));
 let tri=0;for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)for(let k=j+1;k<T.length;k++)if(T[i][j]===T[j][k]&&T[j][k]===T[k][i])tri++;
 return {d,tri,marked:d.slice(0,4).reduce((s,x)=>s+O(x),0)};
}
function construct(t,a,b){
 const U=[t,t-a-b,t+1-a,t+1-b],want=[1,1,2,2],mask=[8,1,3,6];
 const e=U.map((d,i)=>d-want[i]);A.ok(e.every(x=>x>0));
 const m=2*Math.max(...e)+1,N=4+m,T=Array.from({length:N},()=>Array(N).fill(0));
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)T[i][j]=mask[i]>>j&1;
 for(let i=0;i<4;i++)for(let j=0;j<m;j++){T[i][j+4]=+(j<e[i]);T[j+4][i]=1-T[i][j+4];}
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)T[i+4][j+4]=+(i!==j&&(j-i+m)%m<=m/2);
 const s=stats(T);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j)T[i][j]^=1;
 const v=stats(T);
 A.deepEqual(s.d.slice(0,4),U);A.deepEqual(v.d.slice(0,4),[t+1,t+1-a-b,t-a,t-b]);
 A.deepEqual(s.d.slice(4),v.d.slice(4));A.equal(s.tri,v.tri);
 A.equal(v.marked-s.marked,4*a*b);
 return [s.marked,v.marked,s.tri];
}
for(let a=1;a<=4;a++)for(let b=1;b<=4;b++)construct(a+b+3,a,b);
console.log({unit:construct(5,1,1),product:construct(8,2,3)});
