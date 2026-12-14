"use strict";
function run(q, cap=1e7, pset=[3,5,7,11,13,17,19,23,29,31,37,41,43,47], D=46, stop=1,H=6,K=2,L=1000){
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
function dfs(t,w,h,first,last){
nodes++;hist[t]++;
if(t===D){hits.push(w);return;}
if(nodes>=cap||hits.length>=stop)return;
for(let g of gs)if(h+(g>=4)<=K)for(let left of [false,true]){if(left&&t<4)continue; const pos=left?-1:t+1; const nf=g>=4?Math.min(first,pos):first, nl=g>=4?Math.max(last,pos):last; if(nl-nf>=L)continue; if(add(t,g,left)){dfs(t+1,left?g+w:w+g,h+(g>=4),nf+(left?1:0),nl+(left?1:0));if(nodes>=cap||hits.length>=stop)return;}}
}
ms[0].fill(1);
for(let g of gs){
for(let j=0;j<ps.length;j++){const e=(g+1)%ps[j];es[0][j]=e;ms[0][j]=1|(1<<e);}
l[0][0]=r[0][0]=g;dfs(0,''+g,+(g>=4),g>=4?0:Infinity,g>=4?0:-Infinity);if(nodes>=cap||hits.length>=stop)break;
}
return {q,nodes,hits,hist:[...hist]};}


const ps=[3,5,7,11,13,17,19,23,29,31];
const rows=[[6,30,26,141534,"0120210123222123210545640123210"],[10,36,2,1044930,"1201321201232101232165105425052123210"]];
for(const [L,D,count,nodes,w] of rows){
 const A=run(0,2000000,ps,D+1,10000,6,L,L);
 if(A.nodes!==nodes||A.hits.length||A.hist[D]!==count)throw Error("census "+L);
 let a=[...w].map(Number),s=[0],h=a.flatMap((x,i)=>x>=4?[i]:[]);
 for(const g of a)s.push(s.at(-1)+1+g);
 while(a.length>1)a=a.slice(1).map((z,i)=>Math.abs(z-a[i]));
 if(h.at(-1)-h[0]>=L||a[0]<2||ps.concat(37).some(p=>new Set(s.map(x=>x%p)).size===p))throw Error("witness "+L);
}
console.log("Sharp depth 31 for six-slot hulls and 37 for ten-slot hulls.");
