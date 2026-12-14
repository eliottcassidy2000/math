// Proof replay. The DFS is adapted from the original sparse-hot census.
// https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290
"use strict";
function run(q, cap=1e7, pset=[3,5,7,11,13,17,19,23,29,31,37,41,43,47], D=46, stop=1,H=6,K=2){
const ps=pset.filter(p=>p!==q), F=ps.map(p=>p>=32?-1:(2**p-1)|0), Fh=ps.map(p=>p<=32?0:(2**(p-32)-1)|0);
const l=Array.from({length:D+1},()=>new Uint8Array(D+1)),r=Array.from({length:D+1},()=>new Uint8Array(D+1));
const ms=Array.from({length:D+1},()=>new Int32Array(ps.length)),hs=Array.from({length:D+1},()=>new Int32Array(ps.length)), es=Array.from({length:D+1},()=>new Uint8Array(ps.length));
const gs=[4,0,3,2,1,6,5,7,8,9,10,11,12].filter(x=>x<=H);const hits=[],hist=new Uint32Array(D+1);let nodes=0;
function add(t,g,left){
const d=t+1, src=left?l[t]:r[t],dst=left?l[d]:r[d],keep=left?r:l;
dst[0]=g;for(let i=0;i<=t;i++)dst[i+1]=Math.abs(dst[i]-src[i]);
const a=dst[d];if(d>=4&&(a<=1||(left&&dst[t]>=2&&t>=4)))return false;
for(let j=0;j<ps.length;j++){const p=ps[j],s=(g+1)%p,e=(es[t][j]+s)%p;let m=ms[t][j],h=hs[t][j];
if(left){
 if(p<32) m=(((m<<s)|(m>>>(p-s)))&F[j])|1;
 else if(s){const k=p-s;let lo=m<<s|1,hi=(h<<s)|(m>>>(32-s));if(k<32)lo|=(m>>>k)|(h<<(32-k));else if(k===32)lo|=h;else lo|=h>>>(k-32); m=lo;h=hi&Fh[j];}else m|=1;
}else if(e<32)m|=1<<e;else h|=1<<(e-32);
if(m===F[j]&&h===Fh[j])return false;
ms[d][j]=m;hs[d][j]=h;es[d][j]=e;
}
for(let i=0;i<=t;i++)keep[d][i]=keep[t][i];keep[d][d]=a;
return true;
}
function dfs(t,w,h){
nodes++;hist[t]++;
if(t===D){hits.push(w);return;}
if(nodes>=cap||hits.length>=stop)return;
for(let g of gs)if(h+(g>=4)<=K)for(let left of [false,true]){if(left&&t<4)continue;if(add(t,g,left)){dfs(t+1,left?g+w:w+g,h+(g>=4));if(nodes>=cap||hits.length>=stop)return;}}
}
ms[0].fill(1);
for(let g of gs){
for(let j=0;j<ps.length;j++){const e=(g+1)%ps[j];es[0][j]=e;ms[0][j]=1|(1<<e);}
l[0][0]=r[0][0]=g;dfs(0,''+g,+(g>=4));if(nodes>=cap||hits.length>=stop)break;
}
return {q,nodes,hits,hist:[...hist]};}

const Q=[3,5,7,11,13,17,19,23,29,31,37], cases=[{"H":8,"edges":[[[13,17],"313210123213123210132122232101202108402"],[[23],"010132122322212021087012310123222123101"],[[11,17],"212322132120123210132107801321012321021"],[[7],"012021012322212021201322212021024322812"],[[3],"000301103213114400030330303313022203033"],[[11,13],"321021232101321312322120210750123212232"],[[5],"202122013132131202212223131013104021802"]],"minimal":[[[3,5,7,11,13,23],634019],[[3,5,7,11,17,23],711259],[[3,5,7,13,17,23],915697]]},{"H":9,"edges":[[[13,17],"313210123213123210132122232101202108402"],[[23],"010132122322212021087012310123222123101"],[[11,17],"212322132120123210132107801321012321021"],[[11,19],"321232120123210132197013212223221232101"],[[3],"000301103213114400030330303313022203033"],[[11,13],"321021232101321312322120210750123212232"],[[7],"012021012322212021201322212021024322812"],[[5],"202122013132131202212223131013104021802"]],"minimal":[[[3,5,7,11,13,23],1129515],[[3,5,7,11,17,23],1274575],[[3,5,7,13,17,19,23],1793641]]}];
function check(w,H){let v=[...w].map(Number),x=0,X=[0];if(v.length!==39||v.some(a=>a>H)||v.filter(a=>a>=4).length>2)throw Error("invalid word");for(const a of v)X.push(x+=a+1);while(v.length>1)v=v.slice(1).map((a,i)=>Math.abs(a-v[i]));if(v[0]<2)throw Error("not bad");return Q.filter(p=>new Set(X.map(a=>a%p)).size===p);}
for(const {H,edges,minimal} of cases){
  for(const [E,w] of edges)if(check(w,H).join()!==E.join())throw Error("incorrect full signature");
  const trans=[]; for(let m=0;m<1<<Q.length;m++){const W=Q.filter((p,i)=>(m>>i)&1);if(edges.every(([E])=>E.some(p=>W.includes(p)))&&!trans.some(V=>V.every(p=>W.includes(p))))trans.push(W);}
  if(trans.map(String).sort().join(";")!==minimal.map(([W])=>String(W)).sort().join(";"))throw Error("minimal transversal list");
  for(const [W,N] of minimal){const a=run(0,2000000,W,38,1,H,2);if(a.hits.length||a.nodes!==N)throw Error("certificate failed");console.log(H,W,a.nodes,a.hist[37]);}
}
