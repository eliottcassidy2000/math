'use strict';

const assert=(x,m)=>{if(!x)throw Error(m)};
const idx=b=>31-Math.clz32(b);
function H(adj){
 const n=adj.length,N=1<<n,F=N-1, A=new Uint32Array(N*n);
 for(let i=0;i<n;i++)A[(1<<i)*n+i]=1;
 for(let m=1;m<F;m++){
  for(let x=m;x;){const p=x&-x;x^=p;const u=idx(p),a=A[m*n+u];if(!a)continue;
   for(let y=adj[u]&~m;y;){const q=y&-y;y^=q;A[(m|q)*n+idx(q)]+=a;}
  }
 }
 let h=0;for(let i=0;i<n;i++)h+=A[F*n+i];return h;
}
function frame(n,k){
 const a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 if(j===i+1 || !(k&1))a[i]|=1<<j;else a[j]|=1<<i;
 if(j!==i+1)k>>=1;
 }
 return a;
}
function select(M,ord){
 return ord.map((u,i)=>ord.reduce((m,v,j)=>m|(((u===v?i<j:!!(M[u]&(1<<v)))?1:0)<<j),0));
}
function ext(M,msk){
const a=M.slice(),n=M.length;a.push(msk);for(let u=0;u<n;u++)if(!(msk&(1<<u)))a[u]|=1<<n;return a;
}
const range=n=>Array.from({length:n},(_,i)=>i);
function canon(A){
let best=null, mult=0, calls=0;
const score=A.map(row=>row.reduce((s,x)=>s+x,0));
const levels=[...new Set(score)].sort((a,b)=>a-b).map(x=>score.flatMap((y,i)=>x===y?[i]:[]));
function visit(P){
 calls++;
 for(;;){
  const Q=[];
  for(const c of P){
   const m=new Map();
   for(const u of c){const k=P.map(v=>String.fromCharCode(32+v.reduce((s,v)=>s+A[u][v],0))).join("");if(!m.has(k))m.set(k,[]);m.get(k).push(u);}
   for(const k of [...m.keys()].sort())Q.push(m.get(k));
  }
  if(Q.length===P.length)break;P=Q;
 }
 const c=P.findIndex(x=>x.length>1);
 if(c<0){const w=P.flat();let x="";for(let i=0;i<w.length;i++)for(let j=i+1;j<w.length;j++)x+=A[w[i]][w[j]];
  if(best===null||x<best){best=x;mult=1;}else if(x===best)mult++;return;
 }
 for(const u of P[c])visit(P.slice(0,c).concat([[u],P[c].filter(v=>v!==u)],P.slice(c+1)));
}
visit(levels);
return {best,mult,calls,score:score.slice().sort((a,b)=>a-b).join(",")};
}

function cycles(adj){
const q=adj.length, acc=[];
for(let u=0;u<q;u++){
 const p=[u];function D(m){const z=p.at(-1);if(p.length>=3&&p.length%2&&(adj[z]&(1<<u)))acc.push([m,p.length]);
  for(let v=u+1;v<q;v++)if(!(m&(1<<v))&&(adj[z]&(1<<v))){p.push(v);D(m|(1<<v));p.pop();}
 }D(1<<u);
}return acc;
}

const C=new Map();
for(let m=0;m<32768;m++){
  const a=frame(7,m);if(H(a)!==9)continue;
  const cy=cycles(a);
  if(cy.length!==4||cy.some(([x],i)=>cy.slice(i+1).some(([y])=>!(x&y))))continue;
  const A=a.map(row=>range(7).map(v=>(row>>v)&1)), k=canon(A);
  C.set(k.best,{aut:k.mult,m});
}

const D=new Map();
for(let m=0;m<32768;m++){
 const a=frame(7,m);if(H(a)!==31)continue;
 const A=a.map(row=>range(7).map(v=>(row>>v)&1));const K=canon(A);
 D.set(K.best,{a,m});
}
const ds=[...D.keys()].sort(), cs1=[...C.keys()].sort();
const matrix=cs1.map(k=>{
 const {m}=C.get(k),A=frame(7,m);
 const R=ds.map(()=>0);
 for(let u=0;u<7;u++)for(let v=u+1;v<7;v++){
  const Q=A.slice();Q[u]^=1<<v;Q[v]^=1<<u;
  if(H(Q)!==31)continue;
  const z=canon(Q.map(r=>range(7).map(i=>(r>>i)&1))).best;
  R[ds.indexOf(z)]++;
 }
 return R;
});
console.log({from:cs1.map(k=>C.get(k).m),to:ds.map(k=>D.get(k).m),matrix});

assert(C.size===6&&D.size===6&&[...C.values()].every(x=>x.aut===1),"six H9 orbits");
const counted=[...D.values()].every(({a})=>canon(a.map(row=>range(7).map(i=>(row>>i)&1))).mult===1);
assert(counted&&JSON.stringify(matrix)==='[[0,0,0,0,0,0],[1,0,0,1,1,0],[0,0,0,0,0,0],[0,1,1,0,0,0],[0,0,0,0,0,0],[0,0,0,1,1,1]]',"six H31 orbits and arc flips");
const divisors=Array.from({length:30240},(_,i)=>i+1).filter(d=>30240%d===0);
assert(divisors.reduce((a,b)=>a+b)===120960&&30240/9===3360,"arithmetic");
