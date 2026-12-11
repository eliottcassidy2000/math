// node collatz_wrapper_derivative_mod9_20261211.js
'use strict';
function matrix(n,mask){
 let E=Array.from({length:n},()=>Array(n).fill(false)),k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){E[i][j]=!!(mask>>k&1);E[j][i]=!E[i][j];k++;}
 return E;
}
function profile(E){
 const n=E.length, C=new Int32Array(1<<n),P=[[1]];
 for(let a=1;a<1<<n;a++){
  const S=Array.from({length:n},(_,i)=>i).filter(i=>a>>i&1);if(S.length%2===0)continue;
  if(S.length===1){C[a]=1;continue;}
  const x=S[0];function f(u,W){if(!W.length){if(E[u][x])C[a]+=2;return;}for(let v of W)if(E[u][v])f(v,W.filter(w=>w!==v));}
  f(x,S.slice(1));
 }
 for(let a=1;a<1<<n;a++){
   const p=Array(n+1).fill(0),f=a&-a;
   for(let b=a;b;b=(b-1)&a)if((f&b)&&C[b])for(let i=0;i<n;i++)p[i+1]+=C[b]*(P[a^b][i]??0);
   P[a]=p;
 }
 return P.at(-1);
}
function paths(E){
 const n=E.length,R=1<<n,d=new Float64Array(n*R);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let a=1;a<R;a++)for(let i=0;i<n;i++)if(a>>i&1){
  const w=d[a*n+i];if(w)for(let j=0;j<n;j++)if(!(a>>j&1)&&E[i][j])d[(a|(1<<j))*n+j]+=w;
 }
 let h=0;for(let i=0;i<n;i++)h+=d[(R-1)*n+i];return h;
}
function join(B){
 const n=B.reduce((a,b)=>a+b.length,0),E=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<j));let q=0;
 for(const X of B){for(let i=0;i<X.length;i++)for(let j=0;j<X.length;j++)E[q+i][q+j]=X[i][j];q+=X.length;}
 return E;
}
function wrap(E){
 const n=E.length,W=join([[[false]],E,[[false]]]);W[0][n+1]=false;W[n+1][0]=true;return W;
}
const masks=[18509,3514],pads=masks.map(m=>matrix(6,m)),ps=pads.map(profile);
const want=[[0,0,12,0,10,0,1],[0,0,10,0,12,0,1]];
if(ps.some((v,i)=>v.some((c,j)=>c!==want[i][j]))||pads.some(e=>paths(e)!==23))throw Error('pad');
let h=[];
for(let i=0;i<3;i++){const T=join([pads[i===2?1:0],pads[i===0?0:1],matrix(1,0)]);h.push(paths(wrap(T)));}
if(new Set(h.map(x=>x%9)).size!==3||h.some(x=>x%3||x%2!==1))throw Error(['wrapper',h]);
const mod=(x,m)=>((x%m)+m)%m;
function L(a){const m=a.length;return a.map((v,x)=>mod(x*x*v+x*(a[(x+1)%m]-a[(x+m-1)%m]),m));}
for(let e of [1,3,5,7]){
 let a=Array.from({length:9},(_,i)=>mod(i**e,9));
 a=L(a);if(a[1]!==3*(e%3))throw Error('first Taylor digit');
 a=L(L(a));
 const v=3*((e+(e===1?1:0))%3);
 if(a[1]!==v)throw Error('late derivative');
 for(let i=0;i<10;i++){let b=L(a);if(b[1]!==2*a[1]%9)throw Error('late scalar clock');a=b;}
}
console.log({masks,profiles:ps,wrappedHamiltonCounts:h,wrappedMod9:h.map(x=>x%9)});
