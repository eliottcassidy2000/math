"use strict";
const B=[[26,3,4,8],[10,19,7,20],[1,22,16],[6,7,26,1],[8,3,6,23],[8,21,10],[10,26,13,5],[23,6,1,18],[7,17,9,15],[13,16,8,20],[15,9,12],[19,24,23],[18,13,24,0],[12,5,22],[24,0,12],[4,18,17],[2,22,11,5],[13,4,17,21],[0,11,19],[2,14,18,16],[21,20,25],[15,9,12],[2,14,24,5],[25,17,6],[3,11,2,4],[3,14,22],[0,25,23,11]];
const L=[0,5,20,1,3,8,10,21,13,2,9,6,17,23,15,7,4,25,19,16,22,11,12,14,18,26,24],R=[8,21,20,7,7,9,15,12,22,16,13,13,17,17,18,23,3,14,2,2,24,24,24,0,0,11,3];
const cycles=[[2,7,5,1,4,0,3,6,38,41,43,39,42,40,144,148,147,149,145,146,14,11,15,8,10,13,9,12,24,22,26,28,27,23,29,25,60,66,64,78,80,77,79,81,76,150,153,155,151,152,154,96,99,97,101,98,100,18,17,21,16,19,20,70,69,75,72,74,71,73,68,48,47,51,45,46,50,44,49,122,125,123,128,124,127,129,126,166,164,169,165,168,167,112,109,111,108,113,110,58,55,56,54,57,53,59,52,36,33,35,30,34,37,31,32,178,183,181,182,179,180,138,143,139,142,141,137,140,136,114,119,117,120,116,118,121,115,156,163,157,159,161,158,162,160,84,83,86,82,87,85,92,89,90,95,88,94,91,93,102,106,105,103,107,104,130,133,134,132,135,131,184,189,186,185,191,187,188,190,172,174,176,171,173,175,177,170],[63,67,62,61,65]];
const ck=(v,m)=>{if(!v)throw Error(m)}, mod=x=>(x%3+3)%3;
const lab=B.flatMap((a,g)=>a.flatMap(r=>[[g,r,0],[g,r,1]]));
const id=(g,r,b)=>lab.findIndex(x=>x[0]===g&&x[1]===r&&x[2]===b);
const key=(u,v)=>u<v?u+","+v:v+","+u;
const adj=(i,j)=>i!==j&&((lab[i][0]===lab[j][0])!==(lab[i][1]===lab[j][1]));
const n=192,basis=cycles.flatMap(x=>x.map((u,i)=>[u,x[(i+1)%x.length]]));
ck(cycles.map(x=>x.length).join()==="187,5"&&new Set(cycles.flat()).size===n&&basis.every(([u,v])=>adj(u,v)),"basis");
const keys=new Set(basis.map(x=>key(...x)));
ck(keys.size===n,"fresh basis");
const rim=L.map((g,i)=>[id(g,R[i],+(R[(i+26)%27]===R[i])),id(L[(i+1)%27],R[i],0)]);
ck(new Set(rim.map(x=>key(...x))).size===27&&rim.every(e=>keys.has(key(...e))),"pinned rim");
const pos=new Map();cycles.forEach((x,k)=>x.forEach((u,i)=>pos.set(u,[k,i])));
const W=[];let bothInternal=0;
for(let k=0;k<2;k++){
 const p=cycles[k],N=p.length,D=cycles[1-k];
 for(let i=0;i<N;i++){
  const j=(i+1)%N,u=p[i],v=p[j];
  const chord=(z,d)=>p.map((w,l)=>[(N+d*(l-pos.get(z)[1]))%N,w]).filter(([m,w])=>m>=2&&m<=N-3&&m%2===0&&adj(z,w)).sort((x,y)=>x[0]-y[0])[0];
  const a=chord(u,-1),b=chord(v,1),A=D.find(w=>adj(u,w)),C=D.find(w=>adj(v,w));
  if(a&&C!==undefined)W.push([[u,a[1]],[v,C]]);
  else if(b&&A!==undefined)W.push([[v,b[1]],[u,A]]);
  else if(a&&b&&a[0]+b[0]<=N-1){W.push([[u,a[1]],[v,b[1]]]);bothInternal++;}
  else throw Error("no branch for "+[u,v]);
 }
}
const V=lab.map(()=>new Int8Array(n));
let off=0;
for(const p of cycles){
 for(let j=0;j<p.length;j++){
  // Independently solve basis sums = the j-th unit coordinate.
  const step=t=>{let z=t;for(let i=0;i<p.length;i++)z=mod(+(i===j)-z);return z};
  const first=[0,1,2].find(t=>step(t)===t);
  let z=first;for(let i=0;i<p.length;i++){V[p[i]][off+j]=z;z=mod(+(i===j)-z)}
 }
 off+=p.length;
}
const row=([u,v])=>Array.from(V[u],(a,i)=>mod(a+V[v][i]));
for(let i=0;i<n;i++)ck(row(basis[i]).every((z,j)=>z===+(i===j)),"correct inverse");
const pair=([f,g],i)=>{
 ck(adj(...f)&&adj(...g)&&key(...f)!==key(...g)&&!keys.has(key(...f))&&!keys.has(key(...g)),"fresh named probes");
 const F=row(f),G=row(g);
 ck(F[i]!==0||G[i]!==0,"suspect response");
 for(let j=0;j<n;j++)if(j!==i&&(F[j]||G[j]))
  ck(mod(F[i]*G[j]-G[i]*F[j])!==0,"cofactor collision "+[i,j]);
};
W.forEach(pair);
const crossPairs=cycles[1].flatMap(u=>cycles[0].filter(v=>adj(u,v)).map(v=>[u,v]));
for(const e of crossPairs.slice(0,2))ck(row(e).every(Boolean),"zero branch full support");
console.log({basis:n,oddRails:cycles.map(x=>x.length),pinned:rim.length,verifiedSingletonBranches:W.length,bothInternal,crossRimZeroBranch:crossPairs.slice(0,2)});
