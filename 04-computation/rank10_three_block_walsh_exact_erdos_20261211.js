'use strict';
// Exact rank-ten three-block shell certificate. Run with Node.js; no packages.
function divis(A,b,m=128,witness=false){
 const n=A.length,p=A[0].length;
 const C=A.map(a=>a.map(x=>x&(m-1))),B=b.map(x=>x&(m-1)),perm=Array.from({length:p},(_,i)=>i);
 const val=x=>x?31-Math.clz32(x&-x):Math.log2(m);
 let k=0;
 for(;k<Math.min(n,p);k++){
  let ri=-1,cj=-1,v=Math.log2(m);
  outer:for(let i=k;i<n;i++)for(let j=k;j<p;j++){let u=val(C[i][j]);if(u<v){v=u;ri=i;cj=j;if(u===0)break outer;}}
  if(ri===-1)break;
  [C[ri],C[k]]=[C[k],C[ri]];[B[ri],B[k]]=[B[k],B[ri]];
  for(const a of C)[a[cj],a[k]]=[a[k],a[cj]];[perm[cj],perm[k]]=[perm[k],perm[cj]];
  let d=1<<v,P=C[k][k]/d,inv=1;while((P*inv)%m!==1)inv+=2;
  if(B[k]%d)return null;
  for(let i=k+1;i<n;i++){
   let t=C[i][k]/d*inv&(m-1);if(!t)continue;
   B[i]=B[i]-t*B[k]&(m-1);
   for(let j=k;j<p;j++)C[i][j]=C[i][j]-t*C[k][j]&(m-1);
  }
 }
 if(B.slice(k).some(Boolean))return null;
 const X=Array(p).fill(0),Y=Array(p).fill(0);
 if(!witness)return X;
 for(let i=k-1;i>=0;i--){
  let a=B[i];for(let j=i+1;j<p;j++)a-=C[i][j]*X[j];a&=m-1;
  let d=C[i][i]&-C[i][i],t=C[i][i]/d,inv=1;while((t*inv)%m!==1)inv+=2;
  if(a%d)throw Error('bad triangular');X[i]=a/d*inv&(m/d-1);
 }
 for(let i=0;i<p;i++)Y[perm[i]]=X[i];return Y;
}
function make(parts){
 const choose=(n,k)=>{if(k<0||k>n)return 0;let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r;};
 const B=parts.map(n=>Array.from({length:n+1},(_,a)=>Array.from({length:n+1},(_,k)=>{
   let s=0;for(let j=0;j<=k;j++)s+=(j%2?-1:1)*choose(a,j)*choose(n-a,k-j);return s;
 })));
 let out=[[]];for(const b of B)out=out.flatMap(v=>b.map((_,i)=>[...v,i]));
 const W=out.map(x=>out.map(y=>x.reduce((s,a,i)=>s*B[i][a][y[i]],1)));
 const h=x=>x*(x-1)/2%2;
 return {out,W,cost:W[0],H:out.map(x=>h(x.reduce((s,a)=>s+a,0)))};
}
function priorityND(p,j,limit){
 const {W,out,H,cost}=make(p),h=H.map(v=>+(v===j)),d=p.length,N=1<<d;
 const all=h.flatMap((x,i)=>x?[]:[i]),total=all.reduce((s,i)=>s+cost[i],0);
 const v2=n=>n===0?999:31-Math.clz32(Math.abs(n)&-Math.abs(n));const compat=(i,j)=>{
  const z=out[i].map((x,b)=>v2(x-out[j][b])),lo=Math.min(...z);
  return z.filter(x=>x===lo).length%2===0;
 };
 const m=[];
 const choose2=(n,k)=>{let a=1;if(k>n||k<0)return 0;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;};
 const Newton=out.filter(a=>a.reduce((s,v)=>s+v,0)>=4).map(a=>out.map(x=>a.reduce((s,v,i)=>s*((v-x[i])%2?-1:1)*choose2(v,x[i]),1)));
 let Acols=out.map((_,i)=>Newton.reduce((s,r,j)=>s|(BigInt(r[i]&1)<<BigInt(j)),0n));
 let tgt=Newton.reduce((s,r,j)=>{const k=r.reduce((s,v,i)=>s+v*h[i],0);if(k%2)throw Error('parity');return s|(BigInt((k/2)&1)<<BigInt(j));},0n);
 const basis=new Map();
 const red=(x,B)=>{for(const [p,v] of B)if(x&p)x^=v;return x;};
 const ins=(x,B)=>{x=red(x,B);if(x)B.set(x&(-x),x);};
 for(let i=0;i<h.length;i++)if(h[i])ins(Acols[i],basis);
 Acols=Acols.map(x=>red(x,basis));tgt=red(tgt,basis);let passed=0;
 const qC=(R)=>{
  if(R.length<=1)return true;
  for(let m=0;m<(1<<d);m++){
   const a=out[R[0]],a0=a.reduce((s,v,j)=>s+(v>>1)*(m>>j&1?-1:1),0)&3;
   if(R.every(i=>(out[i].reduce((s,v,j)=>s+(v>>1)*(m>>j&1?-1:1),0)&3)===a0))return true;
  }
  return false;
 };

 for(let a=0;a<N;a++){
  const xs=all.filter(i=>out[i].reduce((mask,k,j)=>mask|((k%2)<<j),0)===a);
  const m0=[];
  const go=(p,R,S)=>{if(p===xs.length){m0.push([S,R]);return;}go(p+1,R,S);const i=xs[p];if(R.every(j=>compat(i,j))&&qC([...R,i]))go(p+1,[...R,i],S+cost[i]);};
  go(0,[],0);m0.sort((a,b)=>b[0]-a[0]);m.push(m0);
 }
 const rest=Array(N+1).fill(0);for(let q=N-1;q>=0;q--)rest[q]=rest[q+1]+m[q][0][0];
 const rhs=W.map(row=>-row.reduce((s,v,j)=>s+v*h[j],0)/2);
 let tries=0,best=null;function rec(q,s,om){
  if(s+rest[q]<total-limit)return;
  if(q===N){
   tries++;const filter=new Set(om),B=new Map();
   for(const i of all)if(!filter.has(i))ins(Acols[i],B);
   if(red(tgt,B))return;passed++;
   const cols=out.flatMap((_,i)=>filter.has(i)?[]:[i]);const v=divis(W.map(row=>cols.map(j=>row[j])),rhs,2**(p.reduce((s,x)=>s+x,0)-3),true);
   if(!v)return;
   const w=h.slice();cols.forEach((c,i)=>w[c]+=2*v[i]);if(W.some(r=>r.reduce((t,x,i)=>t+x*w[i],0)%2**(p.reduce((s,x)=>s+x,0)-2)))throw Error('bad');
   const c=w.reduce((s,x,i)=>s+(x&&!h[i]?cost[i]:0),0);if(c<=limit){limit=c-1;best={cost:c,w};}return;
  }
  for(const [a,b] of m[q]){if(s+a+rest[q+1]<total-limit)break;rec(q+1,s+a,om.concat(b));}
 }
 rec(0,0,[]);
 return {p,j,tries,passed,best,lower:total-rest[0]};
}
const parts=[[8,1,1],[7,2,1],[6,3,1],[6,2,2],[5,4,1],[5,3,2],[4,4,2],[4,3,3]];
const counts=[[0,0],[1,1],[24,52],[0,0],[128,736],[4734,1878],[0,0],[309247,73652]];
const attainers=[];
for(const [i,p] of parts.entries())for(const side of [0,1]){
 const r=priorityND(p,side,side?65:85);
 if(r.tries!==counts[i][side]||(side&&r.best)||(!side&&r.best&&r.best.cost!==82))
    throw Error(JSON.stringify(r));
 if(r.best)attainers.push(p.join('+'));
 console.log(JSON.stringify({p,side,candidates:r.tries,nextDigit:r.passed,cost:r.best?.cost??null}));
}
if(attainers.join()!=='5+3+2,4+3+3')throw Error(attainers.join());
const small=Array.from({length:1024},(_,x)=>{
 let k=0;for(let y=x;y;y&=y-1)k++;
 return (k-4)*(k-5)/2;
});
const p=[5,3,2];
const {out}=make(p);
const b=priorityND(p,0,85).best.w;
const pc=z=>{let k=0;for(;z;z&=z-1)k++;return k;};
const large=Array.from({length:1024},(_,x)=>{
 const t=[pc(x&31),pc((x>>5)&7),pc((x>>8)&3)];
 return b[out.findIndex(y=>String(y)===String(t))];
});
for(const [side,W] of [[1,small],[0,large]]){
 let cost=0;
 for(let x=0;x<1024;x++){
  const parity=+(pc(x)*(pc(x)-1)/2%2===side);
  if((W[x]&1)!==parity)throw Error('physical parity');
  if(!parity&&W[x])cost++;
 }
 if(cost!==(side?66:82))throw Error('physical cost');
 for(let y=0;y<1024;y++){
  let s=0;for(let x=0;x<1024;x++)s+=(pc(x&y)%2?-1:1)*W[x];
  if(s%256)throw Error('physical Walsh');
 }
}
