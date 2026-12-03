"use strict";
const A=require("node:assert/strict");
const n=50,M=3, adj=Array.from({length:n},()=>new Uint8Array(n));
const edge=(a,b)=>adj[a][b]=adj[b][a]=1, mod=x=>(x%5+5)%5;
const V=(c,i,j)=>25*c+5*i+mod(j);
for(let c=0;c<2;c++)for(let i=0;i<5;i++)for(let j=0;j<5;j++)edge(V(c,i,j),V(c,i,j+c+1));
for(let i=0;i<5;i++)for(let j=0;j<5;j++)for(let k=0;k<5;k++)edge(V(0,i,j),V(1,k,i*k+j));
const N=adj.map(row=>Array.from(row.keys()).filter(x=>row[x]));
const common=(x,y)=>N[x].filter(z=>adj[y][z]);
for(let x=0;x<n;x++){
 A.equal(N[x].length,7);
 for(let y=x+1;y<n;y++)A.equal(common(x,y).length,1-adj[x][y]);
}
function choose3(xs,fn){for(let i=0;i<xs.length;i++)for(let j=i+1;j<xs.length;j++)for(let k=j+1;k<xs.length;k++)fn(xs[i],xs[j],xs[k]);}
function canonical(a){
 let j=a.indexOf(Math.min(...a));
 const f=a.slice(j).concat(a.slice(0,j)).join(",");
 const b=a.slice().reverse();j=b.indexOf(a[j]);
 const g=b.slice(j).concat(b.slice(0,j)).join(",");
 return f<g?f:g;
}
const rootCounts=new Map(); let S=0;
for(let r=0;r<n;r++)choose3(N[r],(h,i,j)=>{
 const L=[h,i,j].map(x=>N[x].filter(y=>y!==r));
 const P=L.map((v,t)=>v.map(x=>L[(t+1)%3].find(y=>adj[x][y])));
 for(let a=0;a<6;a++)for(let b=0;b<6;b++)for(let c=0;c<6;c++){
  if(P[0][a]===L[1][b]||P[1][b]===L[2][c]||P[2][c]===L[0][a])continue;
  const id=canonical([h,L[0][a],P[0][a],i,L[1][b],P[1][b],j,L[2][c],P[2][c]]);
  S++;rootCounts.set(id,(rootCounts.get(id)||0)+1);
 }
});
const spectra=[{},{}], allTripleLengths=Array(7).fill(0);let D=0, triples=0, witnessGrouped=[0,0], byKind=[[],[]], pairCount=0;
function cyc(P,K,record,kind){
 let seen=new Set(),ans=0,ls=[];
 for(const i of K)if(!seen.has(i)){
  let j=i,r=0;
  while(!seen.has(j)){seen.add(j);j=P[j];r++;}
  A.equal(j,i); if(r===M)ans++;ls.push(r);if(record)allTripleLengths[r]++;
 }
 const key=ls.sort((a,b)=>a-b).join("+");spectra[kind][key]=(spectra[kind][key]||0)+1;return ans;
}
for(let r=0;r<n;r++)for(let s=r+1;s<n;s++)if(!adj[r][s]){
 pairCount++;
 const [w]=common(r,s),H=N[r].filter(x=>x!==w);
 const B=H.map(h=>common(h,s)[0]);
 A.equal(new Set(B).size,6);
 for(const x of B)A.ok(adj[s][x]&&x!==w);
 const cells=H.map((x,i)=>B.map((y,j)=>j===i?-1:common(x,y)[0]));
 const coords=new Map();
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(i!==j)coords.set(cells[i][j],[i,j]);
 A.equal(coords.size,30);
 for(let a=0;a<n;a++)if(a!==r&&a!==s&&!adj[a][r]&&!adj[a][s]){
  const extra=coords.has(a)?coords.get(a):[],P=new Int32Array(6).fill(-1), K=Array.from({length:6},(_,b)=>b).filter(x=>!extra.includes(x));
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(i!==j&&adj[a][cells[j][i]]){
   A.equal(P[i],-1);P[i]=j;
  }
  if(extra.length===0)A.ok(adj[a][w]);
  A.deepEqual(K,[...P.keys()].filter(i=>P[i]>=0));
  A.deepEqual(K,[...P].filter(i=>i>=0).sort((a,b)=>a-b));
  const z=cyc(P,K,s<a,extra.length?1:0);
  if(r<s&&s<a){triples+=z;witnessGrouped[extra.length?1:0]+=z;}
  const col=byKind[extra.length?1:0];col[z]=(col[z]||0)+1;
 }
}
const hist=[0,0,0,0];for(const k of rootCounts.values()){A.ok(k>=1&&k<=3);hist[k]++;}
D=pairCount*6*5*4/3;
A.equal(D,hist[2]+3*hist[3]);A.equal(triples,hist[3]);A.equal(rootCounts.size,S-D+triples);
A.deepEqual(spectra,[{"2+2+2":5250},{"4":31500}]);
console.log({S,D,triples,distinct:rootCounts.size,hist,witnessGrouped,byKind,spectra,allTripleLengths});

const ff=(a,k)=>{let b=1n;for(let j=0;j<k;j++)b*=BigInt(a-j);return b};
const v=3250n,pairs=v*57n*56n/2n,rings=ff(57,21)/42n,dups=pairs*ff(56,21)/21n;
let lo=(v*rings*((55n**21n+1n)*37n-56n)+36n)/37n-dups;
let hi=v*rings*(55n**21n+1n)-dups+2n*pairs*3135n/3n;
A.ok(lo>297n*10n**71n);
console.log({rings:String(rings),dups:String(dups),lo:String(lo),hi:String(hi)});
