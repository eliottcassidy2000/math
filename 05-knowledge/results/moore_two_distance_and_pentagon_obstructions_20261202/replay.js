'use strict';
const ok=(b,m)=>{if(!b)throw Error(m);};
const mod=(x,p)=>(x%p+p)%p;
function graph(d){
 if(d===2)return Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>+[1,4].includes(mod(i-j,5))));
 if(d===3){
  const X=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)X.push((1<<i)|(1<<j));
  return X.map(v=>X.map(w=>+(0===(v&w))));
 }
 const X=[];for(let t=0;t<2;t++)for(let i=0;i<5;i++)for(let x=0;x<5;x++)X.push([t,i,x]);
 return X.map(([t,i,x])=>X.map(([u,j,y])=>{
  if(t===u)return +(i===j&&[t?2:1,t?3:4].includes(mod(y-x,5)));
  return +(t?mod(x-y-i*j,5)===0:mod(y-x-i*j,5)===0);
 }));
}
for(const d of [2,3,7,57]){
 const n=d*d+1,r=(-1+Math.sqrt(4*d-3))/2,s=r+1,k=s/(s-1);
 if(d<57){
  const A=graph(d);
  ok(A.every((row,i)=>row.every((v,j)=>A[j][i]===v&&(v+row.reduce((a,t,k)=>a+t*A[k][j],0))===(1+(i===j?d-1:0)))),'adjacency identity');
 }
 const u=n/(d+(n-1-d)*k),v=k*u,x=Math.acos(1-u),y=Math.acos(1-v);
 ok(Math.abs(1+d*Math.cos(x)+(n-1-d)*Math.cos(y))<1e-10,'spherical row zero');
 ok(Math.abs(v-s*(v-u))<1e-10,'spherical negative eigenspace vanishes');
 const f=(s*(n-1)-d)/(r+s);
 ok(Math.abs(f-Math.round(f))<1e-10,'multiplicity');
 if(d>2)ok(y/x<2,'strict shorter spectrum ratio');
 else ok(Math.abs(y/x-2)<1e-10,'regular pentagon equality');
 if(d===57){
  ok(Math.abs(Math.cos(x)-7/57)<1e-10&&Math.abs(Math.cos(y)+1/399)<1e-10&&f===1729,'exact conditional angles');
  let a=234/57;
  ok(1+a*(1+(a-1)+(a-1)**2)>57,'girth-seven link bound');
  const e=n*d/2,rank=e-n+1,cap=n*116/5;
  ok(rank===89376&&cap===75400&&rank-cap===13976,'hyperbolic filling has homology');
  const faces=n*d/5;
  ok(n-e+faces===-52325,'odd Euler characteristic of all-pentagonal surface');
 }
 console.log(JSON.stringify({d,centeredLeg:r+s,leg:2*d-2,hypotenuse:2*d-1,EuclideanMax:Math.sqrt(k),sphericalMax:y/x,dim:f}));
}
