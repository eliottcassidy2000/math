"use strict";
const assert=require("node:assert/strict");
function graph(n,f) {return Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>a!==b&&!!f(a,b)));}
const C=graph(5,(a,b)=>[1,4].includes((a-b+5)%5));
const pairs=[];
for(let i=0;i<5;i++) for(let j=i+1;j<5;j++) pairs.push([i,j]);
const P=graph(10,(a,b)=>pairs[a].every(i=>!pairs[b].includes(i)));
const mod5=x=>(x%5+5)%5;
const S=graph(50,(a,b)=>{
 if(a>=25&&b<25)[a,b]=[b,a];
 const i=Math.floor(a%25/5), j=Math.floor(b%25/5), x=a%5, y=b%5;
 if(a<25&&b>=25)return mod5(y-x-i*j)===0;
 return i===j&&[a<25?1:2,a<25?4:3].includes(mod5(y-x));
});
function nearPair(G,seed) {
 const n=G.length,d=G[0].filter(Boolean).length, A=graph(n+1,(a,b)=>a===n||b===n||G[a][b]);
 const T=graph(n,()=>false), U=graph(n,()=>false);
 const next=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;};
 const trail=[n], closed=[];
 while(trail.length){
   const a=trail.at(-1), nb=A[a].flatMap((b,i)=>b?[i]:[]);
   if(!nb.length){closed.push(trail.pop());continue;}
   const b=nb[next()%nb.length]; A[a][b]=A[b][a]=false; trail.push(b);
 }
 for(let i=0;i+1<closed.length;i++){
   const [a,b]=[closed[i],closed[i+1]];
   if(a<n&&b<n){T[a][b]=true;U[b][a]=true;}
 }
 for(let z=0;z<n;z++){
   const v=G[z].flatMap((b,i)=>b?[i]:[]);
   for(let i=d-1;i>0;i--){const j=next()%(i+1);[v[i],v[j]]=[v[j],v[i]];}
   for(let i=0;i<d;i++)for(let j=1;j<=(d-1)/2;j++)T[v[i]][v[(i+j)%d]]=U[v[i]][v[(i+j)%d]]=true;
 }
 return [T,U];
}
const scores=T=>T.map(x=>x.filter(Boolean).length);
function ham(T){
 const n=T.length,N=1<<n,F=Array.from({length:N},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)F[1<<i][i]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(F[m][i])
   for(let j=0;j<n;j++)if(!(m>>j&1)&&T[i][j])F[m|1<<j][j]+=F[m][i];
 return F[N-1].reduce((x,y)=>x+y,0);
}
function count(T){
 let k=0;
 for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)for(let l=j+1;l<T.length;l++)
   if(T[i][j]===T[j][l]&&T[j][l]===T[l][i])++k;
 return k;
}
function verify(G,T,U){
 const n=G.length,d=G[0].filter(Boolean).length;
 assert.equal(n,d*d+1);
 let edges=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const c=G[i].filter((a,k)=>a&&G[j][k]).length;
   assert.equal(c,G[i][j]?0:1);
   assert(T[i][j]!==T[j][i]);assert(U[i][j]!==U[j][i]);
   assert.equal(T[i][j]!==U[i][j],G[i][j]);
   edges+=G[i][j];
 }
 assert.equal(edges,n*d/2);
 assert(scores(T).every((s,i)=>s+scores(U)[i]===n-1&&Math.abs(2*s-n+1)<=1));
 assert.equal(count(T),count(U));
 return [edges,count(T)];
}
const [T2,U2]=[graph(5,(a,b)=>[1,2].includes((b-a+5)%5)),graph(5,(a,b)=>[4,2].includes((b-a+5)%5))];
console.log("pentagon",verify(C,T2,U2),ham(T2),ham(U2));
for(const G of [P,S]){
  const [T,U]=nearPair(G,7);
  const ans=verify(G,T,U);
  if(G.length===10){
    console.log("Petersen",ans,ham(T),ham(U),T.map(row=>row.reduce((x,a,i)=>x+(a?1<<i:0),0)),U.map(row=>row.reduce((x,a,i)=>x+(a?1<<i:0),0)));
  } else console.log("Hoffman–Singleton",ans);
}
const n=3250,r=(n-2)/2;
console.log("degree 57 conditional",n*57/2,n*(n-1)*(n-2)/6-n/2*r*r,n*(n-1)/2/375);

function testHessian(G,T){
 const n=G.length,d=G[0].filter(Boolean).length;
 const E=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(G[a][b])E.push(T[a][b]?[a,b]:[b,a]);
 function probe(ids) {
   const score=scores(T);
   for(const i of ids){const[a,b]=E[i];--score[a];++score[b];}
   return -score.reduce((s,t)=>s+t*(t-1)/2,0);
 }
 const base=probe([]), single=E.map((_,i)=>probe([i]));
 const ix=(e,v)=>(e[1]===v)-(e[0]===v);
 for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
   const mix=probe([i,j])-single[i]-single[j]+base;
   const [a,b]=E[i];
   assert.equal(mix,ix(E[j],a)-ix(E[j],b));
 }
 const L=G.map((row,i)=>row.map((z,j)=>i===j?d:-Number(z)));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
   const z=L[i].reduce((s,x,k)=>s+x*L[k][j],0);
   assert.equal(z-(2*d+1)*L[i][j]+n*Number(i===j),1);
 }
}
testHessian(C,T2);
testHessian(P,nearPair(P,7)[0]);
testHessian(S,nearPair(S,7)[0]);
console.log("All pairwise Hessian probes and exact Laplacian identities passed.");
function pack(T){
 const n=T.length, masks=new Map, counts={};
 function walk(min,v,S,L) {
   if(L>=3&&L%2===1&&T[v][min]){counts[L]=(counts[L]||0)+1;masks.set(2**n*L+S,(masks.get(2**n*L+S)||0)+1);}
   for(let j=min+1;j<n;j++)if(!(S>>j&1)&&T[v][j])walk(min,j,S|1<<j,L+1);
 }
 for(let i=0;i<n;i++)walk(i,i,1<<i,1);
 const info=[...masks].map(([k,c])=>[k%(2**n),Math.floor(k/2**n),c]);
 const parts={};
 function add(start,S,L,c){
   if(L.length) parts[L.join("+")]=(parts[L.join("+")]||0)+c;
   for(let i=start;i<info.length;i++){
     const [s,l,x]=info[i];if(!(s&S))add(i+1,S|s,[...L,l].sort((a,b)=>a-b),c*x);
   }
 }
 add(0,0,[],1);
 return parts;
}
const [PT,PU]=nearPair(P,7);
const packs=pack(PT), packs2=pack(PU);
for(const [p,T] of [[packs,PT],[packs2,PU]])assert.equal(1+Object.entries(p).reduce((s,[k,x])=>s+2**k.split("+").length*x,0),ham(T));
console.log("Petersen odd-cycle pack counts:",packs,packs2);

const [KT,KU]=nearPair(P,186);
assert.deepEqual([ham(KT),ham(KU)],[15357,15359]);
function tripleChange(G,T,U) {
 const n=G.length, changed=Array(4).fill(0), up=Array(4).fill(0), down=Array(4).fill(0);
 const tri=(T,i,j,k)=>T[i][j]===T[j][k]&&T[j][k]===T[k][i];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
   const e=Number(G[i][j])+Number(G[j][k])+Number(G[i][k]);
   const a=tri(T,i,j,k),b=tri(U,i,j,k);
   if(a!==b){++changed[e];++(b?up:down)[e];}
 }
 return {changed,up,down};
}
const masks=T=>T.map(row=>row.reduce((x,a,i)=>x+(a?1<<i:0),0));
console.log("Exact +2 Petersen reversal, seed 186",masks(KT),masks(KU),tripleChange(P,KT,KU),pack(KT),pack(KU));
const [ST,SU]=nearPair(S,7);
assert.equal(tripleChange(S,ST,SU).changed[2],50*12);
assert.equal(tripleChange(P,KT,KU).changed[2],10*2);
