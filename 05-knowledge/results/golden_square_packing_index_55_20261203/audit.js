"use strict";
const A=require("node:assert/strict");
const mod=(x,n)=>(x%n+n)%n;
function mv(M,v){return M.map(row=>row[0]*v[0]+row[1]*v[1]);}
function mm(X,Y){return X.map(row=>Y[0].map((_,j)=>row[0]*Y[0][j]+row[1]*Y[1][j]));}
function det(M){return M[0][0]*M[1][1]-M[0][1]*M[1][0];}
const Q=[[0,1],[1,1]],I=[[1,0],[0,1]],R=[[0,-1],[1,0]];
const qp=[I];for(let k=1;k<=11;k++)qp.push(mm(qp[k-1],Q));
function subIQ(k,u){return qp[k].map((row,i)=>row.map((v,j)=>v+u*I[i][j]));}
const mats=[subIQ(4,-1),subIQ(5,-1),subIQ(5,1),subIQ(10,-1)];
A.deepEqual(mats.map(det),[-5,-11,11,-121]);
A.deepEqual(mats[3],[[33,55],[55,88]]);
const caps=[
  [5,3,[[2,-1],[1,2]],2],
  [11,4,[[3,-1],[2,3]],3],
  [55,48,[[7,-6],[1,7]],7]
];
for(const [n,l,B,a] of caps){
 A.equal(det(B),n);
 for(let j=0;j<2;j++)A.equal(mod(B[0][j]+l*B[1][j],n),0);
 for(let x=-a+1;x<a;x++)for(let y=-a+1;y<a;y++)if(x||y)A.ok(mod(x+l*y,n));
 A.equal(Math.max(Math.abs(B[0][0]),Math.abs(B[1][0])),a);
 A.ok(a*a<=n && n<(a+1)**2);
}
for(let i=0;i<2;i++)for(let j=0;j<2;j++)A.equal(mats[3][i][j],11*qp[5][i][j]);
const roots=n=>[...Array(n).keys()].filter(l=>mod(l*l-l-1,n)===0);
A.deepEqual([3,7,21,5,11,55].map(roots),[[],[],[],[3],[4,8],[8,48]]);
for(let x=-11;x<=11;x++)for(let y=-11;y<=11;y++)A.equal(mod(x+4*y,11)===0,mod(-y+8*x,11)===0);
function orbits(l,n){const seen=new Set(),sizes=[];for(let j=0;j<n;j++)if(!seen.has(j)){let t=j,len=0;while(!seen.has(t)){seen.add(t);t=mod(l*t,n);len++}sizes.push(len);}return sizes.sort((a,b)=>a-b);}
A.deepEqual(orbits(48,55),[1,4,5,5,20,20]);
A.deepEqual(orbits(mod(48**4,55),55),[1,1,1,1,1,5,5,5,5,5,5,5,5,5,5]);
let F=[0,1],L=[2,1];for(let i=2;i<=10;i++){F.push(F[i-1]+F[i-2]);L.push(L[i-1]+L[i-2]);}
A.deepEqual([1,2,4,5].map(i=>[F[i],L[i],F[2*i]]),[[1,1,1],[1,3,3],[3,7,21],[5,11,55]]);
console.log({caps,fullAction:orbits(48,55),oddAction:orbits(mod(48**4,55),55)});

for(const [n,l,B,a] of caps){
 const occupied=new Set();for(let x=0;x<a;x++)for(let y=0;y<a;y++)occupied.add(mod(x+l*y,n));
 A.equal(occupied.size,a*a);
 const missing=[...Array(n).keys()].filter(v=>!occupied.has(v));
 A.ok(!missing.some(v=>[v,v+1,v+l,v+l+1].every(w=>!occupied.has(mod(w,n)))));
 if(n===55)A.deepEqual(missing,[7,8,9,10,11,12]);
}