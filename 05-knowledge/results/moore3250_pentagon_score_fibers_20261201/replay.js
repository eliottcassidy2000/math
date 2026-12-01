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
{
const P=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)P.push([i,j]);
const E=[],K=Array.from({length:10},()=>Array(10).fill(-1));
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(P[i].every(v=>!P[j].includes(v))){K[i][j]=K[j][i]=E.length;E.push([i,j]);}
const cycles=[];
function visit(p){
 const a=p.at(-1), f=p[0];
 if(p.length>=5&&K[a][f]>=0&&p[1]<a){
   let support=0, directed=0;
   for(let j=0;j<p.length;j++){
    const x=p[j],y=p[(j+1)%p.length],b=1<<K[x][y];
    support|=b;if(x<y)directed|=b;
   }
   cycles.push({p,support,directed});
 }
 for(let i=f+1;i<10;i++)if(K[a][i]>=0&&!p.includes(i))visit([...p,i]);
}
for(let i=0;i<10;i++)visit([i]);
assert.equal(cycles.filter(c=>c.p.length===5).length,12);
const families=new Map();
for(let m=0;m<1<<15;m++){
 const s=Array(10).fill(0);
 for(let i=0;i<E.length;i++)s[E[i][(m>>i&1)?0:1]]++;
 if(s.some(d=>d!==1&&d!==2))continue;
 const k=s.reduce((m,v,i)=>m+((v===2)<<i),0);
 if(!families.has(k))families.set(k,[]);
 families.get(k).push(m);
}
function components(F,cap){
 const todo=new Set(F), C=[], moves=cycles.filter(c=>c.p.length<=cap);
 while(todo.size){
  const root=todo.values().next().value, Q=[root];todo.delete(root);
  for(let a=0;a<Q.length;a++)for(const z of moves){
   const i=Q[a],ori=i&z.support;
   if(ori!==z.directed&&ori!==(z.directed^z.support))continue;
   const j=i^z.support;if(todo.delete(j))Q.push(j);
  }
  C.push(Q);
 }
 return C;
}
assert.equal(families.size,252);
for(const F of families.values())assert.equal(components(F,5).length,1);
console.log("All 252 balanced Petersen fibers are pentagon-connected.");

}

for(const G of [C,P,S]){
 const n=G.length,d=G[0].filter(Boolean).length;
 const N=G.map(r=>r.flatMap((e,i)=>e?[i]:[]));
 let count=0;
 for(let a=0;a<n;a++)for(const b of N[a])for(const c of N[b])if(c!==a)
   for(const z of N[c])if(z!==b){
     const close=N[z].filter(w=>G[a][w]);
     assert.equal(close.length,1);
     assert.equal(new Set([a,b,c,z,close[0]]).size,5);
     ++count;
   }
 assert.equal(count/10,n*d*(d-1)**2/10);
 const root=0;
 const parents=N[0];
 const branch=N.map((_,v)=>v===0||G[0][v]?-1:parents.find(p=>G[p][v]));
 let extra=0, petals=[];
 for(let i=0;i<parents.length;i++)for(let j=i+1;j<parents.length;j++){
   const M=[];
   for(let u=0;u<n;u++)if(branch[u]===parents[i])
     for(const v of N[u])if(branch[v]===parents[j])M.push([u,v]);
   assert.equal(M.length,d-1);
   assert.equal(new Set(M.map(e=>e[0])).size,d-1);
   assert.equal(new Set(M.map(e=>e[1])).size,d-1);
   if(i%2===0&&j===i+1)petals.push([0,parents[i],...M[0],parents[j]]);
   extra+=M.length;
 }
 assert.equal(extra,n*d/2-n+1);
 let used=new Set;
 for(const p of petals)for(let i=0;i<5;i++){
   let a=p[i],b=p[(i+1)%5];if(a>b)[a,b]=[b,a];
   assert(G[a][b]);const k=a*n+b;assert(!used.has(k));used.add(k);
 }
 assert.equal(petals.length,Math.floor(d/2));
 console.log({d,pentagons:count/10,rootBasis:extra,edgeDisjointRootPetals:petals.length});
}
const [T]=nearPair(P,95), U=T.map(r=>r.slice()), p=[1,6,2,4,9];
const flags=p.map((a,i)=>T[a][p[(i+1)%5]]);
assert(flags.every(f=>f===flags[0]));
for(let i=0;i<5;i++){
 const a=p[i],b=p[(i+1)%5];
 assert(P[a][b]);U[a][b]=!U[a][b];U[b][a]=!U[b][a];
}
assert.deepEqual(scores(T),scores(U));
assert.deepEqual([ham(T),ham(U)],[15393,15395]);
assert.equal(15394%3,1);
console.log("One directed Petersen pentagon: H 15393 -> 15395 at the same labeled score.");
const n=3250,d=57;
assert.equal(n*d*(d-1)**2/10,58094400);
assert.equal(Math.ceil(n*d/(50*(1+d/24))),1098);
assert.equal(d*(d-1)**2/2,89376);
