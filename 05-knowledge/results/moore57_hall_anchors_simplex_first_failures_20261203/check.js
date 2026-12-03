"use strict";
const A=require("node:assert/strict"),fs=require("node:fs"),path=require("node:path");
const q=56,d=57, N=3250, alpha="abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789";
const rows=[[],[],[1],[2,3],[3,1,2],[4,6,1,7],[5,2,6,9,7],[6,9,11,1,4,10],[7,11,9,13,1,18,16],[9,5,17,10,12,2,4,16],[17,7,20,16,8,11,3,13,14]];
const indices=Array.from({length:d},(_,i)=>i), address=Array.from({length:q},(_,i)=>i);
const V=(i,x)=>58+q*i+x;
const empty=()=>indices.map(()=>[]);
function put(R,i,j,P){
 A.ok(!R[i][j]&&!R[j][i]);
 A.equal(new Set(P).size,q);
 const Q=[];for(const x of address)Q[P[x]]=x;
 R[i][j]=P.slice();R[j][i]=Q;
}
function known(){
 const R=empty();
 const p=path.join(__dirname,"../moore57_shared_edge_boards_20261128/matching_witness.txt");
 for(const l of fs.readFileSync(p,"utf8").trim().split(/\r?\n/)){
  const [a,b,P]=l.trim().split(/\s+/);put(R,+a,+b,[...P].map(x=>alpha.indexOf(x)));
 }
 return R;
}
function eleven(){
 const R=empty();
 for(let j=1;j<11;j++)for(let i=0;i<j;i++){
  const k=i===0?0:rows[j][i-1];
  put(R,i,j,address.map(x=>x<21?(x+k)%21:21+(x-21+k)%35));
 }
 return R;
}
function verify(R){
 const adj=Array.from({length:N},()=>[]);let edges=0;
 function add(a,b){adj[a].push(b);adj[b].push(a);edges++;}
 for(const i of indices){
   add(0,i+1);for(const x of address)add(i+1,V(i,x));
   for(let j=i+1;j<d;j++)if(R[i][j])for(const x of address)if(R[i][j][x]>=0)add(V(i,x),V(j,R[i][j][x]));
 }
 const seen=new Int32Array(N).fill(-1);
 for(let v=0;v<N;v++){
  A.ok(adj[v].length<=57);seen[v]=v;
  for(const w of adj[v]){A.ok(seen[w]!==v);seen[w]=v;}
  for(const w of adj[v])for(const z of adj[w])if(z!==v){A.ok(seen[z]!==v);seen[z]=v;}
 }
 return {edges,saturated:adj.filter(r=>r.length===57).length};
}
function orbit(R,a,b,c){
 const seen=new Set(),L=[];
 for(const x of address)if(!seen.has(x)){
   let v=x,S=[];do{S.push(v);seen.add(v);v=R[c][a][R[b][c][R[a][b][v]]];}while(v!==x);
   L.push(S);
 }
 return L;
}
function extend(R,a,b,fresh){
 const used=address.map(()=>new Uint8Array(q));
 for(const x of address)used[x][R[a][b][x]]=1;
 for(const i of indices)if(i!==a&&i!==b&&R[a][i]&&R[i][b])for(const x of address){
   const y=R[i][b][R[a][i][x]];A.equal(used[x][y],0);used[x][y]=1;
 }
 for(const z of fresh){
  A.ok(!R[z].some(Boolean));
  const byB=new Int32Array(q).fill(-1);
  function aug(x,seen){
   for(const y of address)if(!used[x][y]&&!seen[y]){
    seen[y]=1;
    if(byB[y]<0||aug(byB[y],seen)){byB[y]=x;return true;}
   }
   return false;
  }
  for(const x of address)A.ok(aug(x,new Uint8Array(q)));
  const P=[];
  for(const y of address){const x=byB[y];P[x]=y;used[x][y]=1;}
  put(R,a,z,address);put(R,z,b,P);
 }
}
function mixing(R,a,b,c,S){
 const inside=new Set(S);
 for(const x of S){let miss=0,stay=0;
  for(const z of indices)if(z!==a&&z!==b&&z!==c){
   const y=R[b][a][R[z][b][R[a][z][x]]];
   if(inside.has(y))stay++;else miss++;
  }
  A.equal(stay,S.length-2);A.equal(miss,q-S.length);
 }
}
let R=eleven();
A.deepEqual(orbit(R,0,1,2).map(x=>x.length),[21,35]);
extend(R,0,1,indices.slice(11));
A.deepEqual(verify(R),{edges:11481,saturated:170});
for(const S of orbit(R,0,1,2))mixing(R,0,1,2,S);

R=known();
A.deepEqual(verify(R),{edges:13889,saturated:58});
extend(R,2,10,[0,28,56]);
A.deepEqual(verify(R),{edges:14225,saturated:58});
A.deepEqual(orbit(R,2,10,14).map(x=>x.length),[12,21,21,2]);

const F=known();R=empty();
for(const [a,b] of [[2,10],[2,14],[10,14]])put(R,a,b,F[a][b]);
extend(R,2,10,indices.filter(i=>![2,10,14].includes(i)));
A.deepEqual(verify(R),{edges:9465,saturated:170});
for(const S of orbit(R,2,10,14))mixing(R,2,10,14,S);
console.log("11-branch seed, all 190 strips + three fresh branches, original two-21-orbit triangle + two saturated anchors: verified");

function fillBoth(R,anchors,seed){
 const N0=Array.from({length:N},()=>[]), ASet=new Set(anchors),newStrips=[];
 const ed=(x,y)=>{N0[x].push(y);N0[y].push(x)};
 for(let i=0;i<d;i++){ed(0,i+1);for(const x of address)ed(i+1,V(i,x));for(let j=i+1;j<d;j++)if(R[i][j])for(const x of address)ed(V(i,x),V(j,R[i][j][x]));}
 function random(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;}
 function allowed(v){
   const m=new Uint8Array(N);m[v]=1;
   for(const w of N0[v]){m[w]=1;for(const x of N0[w]){m[x]=1;for(const y of N0[x])m[y]=1;}}
   return m;
 }
 function match(G){
   const Q=new Int32Array(q).fill(-1);
   function aug(i,seen){for(const j of G[i])if(!seen[j]){seen[j]=1;if(Q[j]<0||aug(Q[j],seen)){Q[j]=i;return true;}}return false;}
   let score=0;for(const i of address)if(aug(i,new Uint8Array(q)))score++;
   return [score,Q];
 }
 let last=[];
 while(1){
   let best=null;last=[];
   for(const a of anchors){
    if(!indices.some(b=>b!==a&&!R[a][b]))continue;
    const masks=address.map(x=>allowed(V(a,x)));
    for(const b of indices)if(b!==a&&!R[a][b]&&(!ASet.has(b)||a<b)){
      const g=masks.map(m=>address.filter(x=>!m[V(b,x)]).map(x=>[random(),x]).sort((a,b)=>a[0]-b[0]).map(x=>x[1]));
      let [score,Q]=match(g); let cost=g.reduce((c,r)=>c+r.length,0),r={a,b,Q,cost,score};
      if(score<q)last.push([a,b,score,[...Q]]);
      else if(!best||cost<best.cost)best=r;
    }
   }
   if(!best)break;
   const {a,b,Q}=best,P=[];
   for(let x=0;x<q;x++){P[Q[x]]=x;ed(V(a,Q[x]),V(b,x));}
   put(R,a,b,P);newStrips.push([a,b,P]);
 }
 return {newStrips,last};
}

R=known();
const near=fillBoth(R,[2,10],117);
A.equal(near.newStrips.length,97);
A.deepEqual(near.last.map(x=>x.slice(0,3)),[[10,52,31]]);
const [a,b,total,back]=near.last[0],mp=Array(q).fill(-1);
for(const y of address)if(back[y]>=0)mp[back[y]]=y;
R[a][b]=mp;R[b][a]=back;
A.deepEqual(verify(R),{edges:19352,saturated:145});
A.deepEqual(orbit(R,2,10,14).map(x=>x.length),[12,21,21,2]);
console.log("Full 190-strip seed extended to 19,352 edges, 145 saturated sites; 25 missing anchor contacts.");

function extendTranslation21(){
 const m=21,d=11,full=(1n<<21n)-1n;
 const G=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j||i===0||j===0?0:i<j?rows[j][i-1]%m:(m-rows[i][j-1]%m)%m));
 const B=G.map(()=>G.map(()=>Array(m).fill(full)));
 for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(i!==j){
  const f=[G[i][j],...G.map((_,k)=>k).filter(k=>k!==i&&k!==j).map(k=>(G[i][k]+G[k][j])%m)];
  for(let v=0;v<m;v++)for(const o of f)B[i][j][v]&=~(1n<<BigInt((v-o+m)%m));
 }
 const pop=b=>{let n=0;for(;b;b&=b-1n)n++;return n;};
 const index=b=>{let n=0;for(;b>1n;b>>=1n)n++;return n;};
 const x=G.map(()=>-1);x[0]=0;let count=0;
 function solve(U){
  count++;let k=-1,best=m+1;
  for(let i=1;i<d;i++)if(x[i]<0&&pop(U[i])<best){k=i;best=pop(U[i]);}
  if(k<0)return true;
  for(let b=U[k];b;b&=b-1n){
   const v=index(b&-b);x[k]=v;
   if(solve(U.map((u,j)=>x[j]===-1?u&B[k][j][v]:u)))return true;
   x[k]=-1;
  }
  return false;
 }
 A.equal(solve(G.map((_,i)=>i===0?1n:B[0][i][0])),false);A.equal(count,117);
}
extendTranslation21();
const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return Math.round(x);};
function simplex(d,X){
 const coin=[];for(let j=1;choose(j+d-1,d)<=X;j++)coin.push(choose(j+d-1,d));
 const dp=[0];for(let n=1;n<=X;n++)dp[n]=1+Math.min(...coin.filter(x=>x<=n).map(x=>dp[n-x]));
 return dp;
}
A.equal(simplex(4,29).findIndex(x=>x>6),29);
const p5=simplex(5,220);
A.equal(p5.findIndex(x=>x>7),38);A.equal(p5[220],10);
for(let d=6;d<=16;d++)A.equal(simplex(d,4*d+3).findIndex(x=>x>d+2),4*d+3);
console.log("Strict translation extension excluded for this seed; simplex thresholds verified.");
