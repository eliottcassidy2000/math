
const assert=require("node:assert/strict");
const range=n=>Array.from({length:n},(_,i)=>i);
function moore(d){
 if(d===3){
  return range(10).map(i=>range(10).filter(j=>i!==j&&!( ((i<5)?[[0,1],[0,2],[0,3],[0,4],[1,2]][i]:[[1,3],[1,4],[2,3],[2,4],[3,4]][i-5]).some(k=>[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]][j].includes(k)))));
 }
 return range(50).map(a=>range(50).filter(b=>{
 const X=a<25,Y=b<25,i=Math.floor(a/5)%5,j=Math.floor(b/5)%5,x=a%5,y=b%5;
 if(X===Y)return i===j&&(X?[1,4]:[2,3]).includes((y-x+5)%5);
 return X?(y-x-i*j)%5===0:(x-y-i*j)%5===0;
 }));
}
function chart(G){
 const head=G[0],s=new Set([0,...head]);const f=head.map(v=>G[v].filter(x=>!s.has(x)));
 const d=head.length,q=d-1,n=d*q;
 assert.equal(G.length,d*d+1);assert(f.every(a=>a.length===q));assert.equal(new Set(f.flat()).size,n);
 const p=f.map((a,i)=>f.map((b,j)=>i===j?null:a.map(v=>{let hits=b.flatMap((w,k)=>G[v].includes(w)?[k]:[]);assert.equal(hits.length,1);return hits[0];})));
 return {d,q,n,p,f};
}
function adj(Q,p=Q.p){
 const {d,q,n}=Q,B=range(n).map(()=>[]);
 for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(i!==j)for(let a=0;a<q;a++)B[i*q+a].push(j*q+p[i][j][a]);
 return B;
}
function residual(Q,B){
 const {d,q,n}=Q;let energy=0;const S=new Set(), table=range(d).map(()=>range(d).map(()=>0));
 for(let u=0;u<n;u++){
  const row=new Int32Array(n);for(const v of B[u]){row[v]++;for(const w of B[v])row[w]++;}
  const i=Math.floor(u/q);for(let v=0;v<n;v++){const j=Math.floor(v/q),e=row[v]-(i===j?(u===v?q:0):1);if(e){energy+=e*e;S.add(i);table[i][j]+=e*e;}}
 }
 return {energy,active:S.size,table};
}
function dot(a,b){return a.reduce((s,v,i)=>s+v*b[i],0);}
function edgeStar(Q,i,j,p){
 const y=range(Q.n).map(()=>0);
 for(let a=0;a<Q.q;a++){
  const z=a===0?1:a===1?-1:0;
  y[i*Q.q+a]-=z;y[j*Q.q+p[i][j][a]]+=z;
 }return y;
}
for(const d of [3,7]){
 const Q=chart(moore(d)),B=adj(Q);
 assert.equal(residual(Q,B).energy,0);
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)for(let k=0;k<d;k++)if(k!==i&&k!==j){
  const y=edgeStar(Q,i,j,Q.p),z=edgeStar(Q,i,k,Q.p);
  const mz=B.map((r,a)=>d*z[a]+r.reduce((s,b)=>s+z[b],0));
  const v=[1,-1,...range(Q.q-2).map(()=>0)];
  const h=v.map((_,a)=>Q.p[k][i][Q.p[j][k][Q.p[i][j][a]]]);
  let t=0;for(let a=0;a<Q.q;a++)t+=v[a]*v[h[a]];
  assert.equal(dot(y,mz),2*(d-2)+t);
 }

 if(d===7){
  const swap=range(Q.q);[swap[1],swap[2]]=[swap[2],swap[1]];
  const gauge=Q.p.map((row,i)=>row.map((p,j)=>p===null?null:range(Q.q).map(x=>j===0?swap[p[x]]:i===0?p[swap[x]]:p[x])));
  function probe(p){const board=adj(Q,p);const y=edgeStar(Q,0,1,p),z=edgeStar(Q,0,2,p);const mz=board.map((r,i)=>d*z[i]+r.reduce((s,j)=>s+z[j],0));return dot(y,mz);}
  assert.equal(residual(Q,adj(Q,gauge)).energy,0);
  assert.equal(probe(Q.p),8);assert.equal(probe(gauge),10);
  console.log({HoffmanSingletonCrossProjectionNumerators:[8,10],denominator:36});
 }
 const changed=structuredClone(Q.p);
 [changed[0][1][0],changed[0][1][1]]=[changed[0][1][1],changed[0][1][0]];
 for(let a=0;a<Q.q;a++)changed[1][0][changed[0][1][a]]=a;
 const R=residual(Q,adj(Q,changed));
 const bc=adj(Q,changed);const has=bc.map(a=>new Set(a));let triangles=0,squares=0;
 for(let a=0;a<Q.n;a++)for(let b=a+1;b<Q.n;b++){
  const common=bc[a].filter(u=>has[b].has(u)).length;
  if(has[a].has(b))triangles+=common;
  squares+=common*(common-1)/2;
 }
 triangles/=3;squares/=2;
 assert.equal(R.energy,12*triangles+8*squares);
 console.log({d,oneMatchingSwap:{energy:R.energy,active:R.active,triangles,squares},normalizedFirstStarCycles: d===7?Q.p[0][1].map((_,a)=>Q.p[2][0][Q.p[1][2][Q.p[0][1][a]]]):null});
}
