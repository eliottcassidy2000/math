"use strict";
// Run: node 04-computation/gilbreath_mixed_extremal_seams_20261214.js
const tapes=["01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012","01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010"];
const A=tapes.map(w=>{let s=0;return [0,...Array.from(w,g=>s+=Number(g)+1)];});
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
function missing(a,p){const used=new Set(a.map(x=>x%p));return Array.from({length:p},(_,x)=>x).filter(x=>!used.has(x));}
const m=P.map(p=>A.map(a=>missing(a,p)));
const allowed=P.map((p,k)=>A.map((a,i)=>A.map((_,j)=>[...new Set(m[k][i].flatMap(x=>m[k][j].map(y=>(x-y-a.at(-1)%p+2*p)%p)))])));
let matches=0,overlap=0,unanimous=P.slice();
for(const w of tapes)for(const v of tapes)for(let h=1;h<=38;h++){
 if(w.slice(h)!==v.slice(0,38-h))continue;
 let s=0;const b=[0,...Array.from(w+v.slice(38-h),g=>s+=Number(g)+1)];
 matches++;overlap+=Number(h<38);unanimous=unanimous.filter(p=>!missing(b,p).length);
}
if(matches!==168||overlap!==68||unanimous.join()!=="19,23")throw Error("abutment census");
const R=A.map(()=>A.map(()=>[0]));let Q=1;
for(let k=0;k<8;k++){
 const p=P[k],inv=Array.from({length:p},(_,x)=>x).find(x=>((Q%p)*x)%p===1);
 for(let i=0;i<10;i++)for(let j=0;j<10;j++)R[i][j]=R[i][j].flatMap(r=>allowed[k][i][j].map(h=>r+Q*((h-r%p+p)*inv%p)));
 Q*=p;
}
const result={}, starts={}, witnesses={}; let classes=0;
for(let i=0;i<10;i++)for(let j=0;j<10;j++)for(const r of R[i][j]){
 classes++;const s=r||Q;const a=A[i].at(-1), group=(i<4?"T":"F")+(j<4?"T":"F");
 // Initial expected upper bound is less than Q; larger periodic lifts cannot improve it.
 if(P.some((p,k)=>k>=8&&!allowed[k][i][j].includes(s%p)))continue;
 if(result[group]===undefined||s<result[group]){result[group]=s;witnesses[group]=[i,j];}
 starts[group]=Math.min(starts[group]??Infinity,s+a);
}
const exp={TT:64579405,TF:2319598,FT:2319598,FF:24249117};
for(const g of Object.keys(exp))if(result[g]!==exp[g]||starts[g]!==exp[g]+108)throw Error("seam "+g);
if(Q!==111546435||classes!==236)throw Error("CRT classes");
const W=Q/23, cap=14;let prev=0,first=0,run=0,max=0,head=0,cut=false;
function gap(d){if(d>cap){if(!cut)head=run;cut=true;run=0;}else{run+=d;max=Math.max(run,max);}}
for(let a=1;a<W;a++)if(P.slice(0,7).every(p=>a%p)){
 if(prev)gap(a-prev);else first=a;prev=a;
}
gap(W+first-prev);max=Math.max(max,run+head);
if(!cut||max!==506042)throw Error("capped component");
console.log({matches,overlap,unanimous,Q,classes,result,starts,witnesses,cap,max});
undefined