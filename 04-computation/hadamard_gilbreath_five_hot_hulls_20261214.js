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

/* Canonical bad-parent search adapted from the seminar's
   gilbreath_sparse_hot_quotas_and_essential_primes_20261214.js,
   pinned at 5e701b0065ba15aa941be643e3864193dca92290. */
const ps=[3,5,7,11,13,17,19,23,29,31,37],wheel=[3,5,7,11,13,17,23];
const cap=8000000,stop=10000;
const census=run(0,cap,ps.slice(0,-1),36,stop,6,5);
const small=run(0,cap,wheel,39,stop,6,5);
const assert=(b)=>{if(!b)throw Error("certificate mismatch")};
function read(w){let row=[...w].map(Number),s=[0];for(const g of row)s.push(s.at(-1)+g+1);while(row.length>1)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));return [row[0],ps.filter(q=>new Set(s.map(x=>x%q)).size===q)];}
function children(a,tests){return [...new Set(a.flatMap(w=>[0,1,2,3].flatMap(g=>[g+w,w+g])))].filter(w=>{const [h,p]=read(w);return h>=2&&!p.some(q=>tests.includes(q));});}
function hull(w){const h=[...w].flatMap((x,i)=>x>=4?[i]:[]);assert(h.length===5);return h.at(-1)-h[0];}
assert(census.nodes===2079488&&census.hits.length===10);
const a=census.hits.filter(w=>{const [h,p]=read(w);return h>=2&&!p.length;});
assert(a.length===10&&a.map(hull).sort((x,y)=>x-y).join()==="13,13,18,18,19,19,20,20,31,31");
const b=children(a,ps);
assert(b.length===6&&b.map(hull).sort((x,y)=>x-y).join()==="18,18,19,19,20,20"&&children(b,ps).length===0);
assert(small.nodes===2090310&&small.hist.slice(36,40).join()==="18,6,2,0");
assert(children(a,wheel).length===6);
const c=children(b,wheel);
assert(c.length===2&&c.every(w=>read(w)[1].join()==="19"));
console.log({a,b,c,cutoff:38,smallWheelCutoff:39,soleVeto:19});
