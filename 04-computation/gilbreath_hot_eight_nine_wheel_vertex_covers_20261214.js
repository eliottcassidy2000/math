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
const ps=[2,3,5,7,11,13,17,19,23,29,31,37];
function sat(w,H){let r=[...w].map(Number),s=[0];if(w.length!==39||r.some(x=>x>H)||r.filter(x=>x>=4).length>2)throw Error("w");for(let x of r)s.push(s.at(-1)+2*(x+1));while(r.length>1)r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));if(r[0]!==2)throw Error("apex");return ps.filter(p=>new Set(s.map(x=>x%p)).size===p);}
const base=[[[3],"000301103213114400030330303313022203033"],[[5],"202122013132131202212223131013104021802"],[[7],"012021012322212021201322212021024322812"],[[23],"010132122322212021087012310123222123101"]],edges=[[[11,13],"321021232101321312322120210750123212232"],[[11,17],"212322132120123210132107801321012321021"],[[13,17],"313210123213123210132122232101202108402"]],edge9=[[11,19],"321232120123210132197013212223221232101"];
for(const [s,w] of [...base,...edges])if(sat(w,8).join()!==s.join())throw Error(w);
if(sat(edge9[1],9).join()!==edge9[0].join())throw Error("edge9");
for(const [H,wheel,count] of [[9,[3,5,7,11,13,23],4],[9,[3,5,7,11,17,23],6],[8,[3,5,7,13,17,23],8],[9,[3,5,7,13,17,19,23],8]]){
 const a=run(0,2500000,wheel,38,1,H,2);
 if(a.nodes>=2500000||a.hits.length||a.hist[37]!==count)throw Error(JSON.stringify([H,wheel,a.nodes,a.hits,a.hist[37]]));
}
console.log("four sufficient wheels and eight exact exhaustion witnesses replayed");
