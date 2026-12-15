'use strict';

const P=[3,5,7,11,13],Q=15015,D=[0,1,2,3,4,5,5,4,3,2,1,0],F=[];
for(let w=0;w<1024;w++){const a=[0];let i=0;for(const z of D)a.push(a.at(-1)+(z?(w>>i++&1?z:-z):0));let z=a.map(v=>v-Math.min(...a)),T=z.reduce((a,b)=>a+b);const A=P.map(p=>Array.from({length:p},(_,m)=>m).filter(m=>{let s=0,M=1;for(let v of z){s=(s+2*(m+v))%p;M|=1<<s}return M!==(1<<p)-1}));F.push({w,T,A})}
const crt=P.map(p=>{let k=Q/p;for(let v=1;v<p;v++)if(k*v%p===1)return k*v});
let cache=new Map();function classes(w,f){const key=w*32+f;if(cache.has(key))return cache.get(key);let R=[0];for(let j=0;j<5;j++){let A=f>>j&1?[0]:F[w].A[j],n=[];for(let a of R)for(let b of A)n.push((a+b*crt[j])%Q);R=n}cache.set(key,R);return R}
const mask=r=>P.reduce((m,p,j)=>m+((r%p===0?1:0)<<j),0);
function minm(r,w,f){let m=Q;for(const a of classes(w,f)){let y=r*a%Q;if(y&&y<m)m=y}return m}
let last=[0,0], cases=0, which=[],v=[],stricts=new Set(),ties=[];
for(let r=0;r<Q;r++){
 let f=mask(r),w0=r%3?87:155,m0=minm(r,w0,f),r0=r||Q;
 v.push(m0);
 let mult=P.reduce((z,p,j)=>z*(f>>j&1?p:1),1),bound=13*(m0-mult);
 if(bound<r0)continue;
 for(let w=0;w<1024;w++){
  if(w===w0)continue;const diff=F[w].T-F[w0].T;
  if(diff<1||diff*r0>bound||P.some((_,j)=>!(f>>j&1)&&F[w].A[j].length===0))continue;
  let m=minm(r,w,f),B=13*(m0-m); cases++;for(let s=r0;s*diff<B;s+=Q)stricts.add(s); if(B>0&&B%diff===0&&B/diff>=r0&&(B/diff-r0)%Q===0)ties.push([B/diff,w,m,w0,m0]);
  for(let strict=0;strict<=1;strict++){
   let high=Math.floor((B-strict)/diff);
   if(high<r0)continue;
   let s=r0+Q*Math.floor((high-r0)/Q);
   if(s>last[strict]){last[strict]=s;which[strict]=[s,w,m,w0,m0,diff,B]}
  }
 }
}
const witnesses=P.map(p=>{let d=Q/p,i=v.findIndex((x,j)=>x!==v[(j+d)%Q]);return [p,d,i,v[i],v[(i+d)%Q]]});
if(last.join()!=='16016,16016'||cases!==502||stricts.size!==50||ties.length||witnesses.some(a=>a[2]<0))throw Error('certificate');console.log({last,which,cases,witnesses,strict:stricts.size,ties});
