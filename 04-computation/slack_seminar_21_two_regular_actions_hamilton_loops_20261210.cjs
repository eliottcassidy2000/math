// Node 18+: exact control on the four simultaneous-action tournaments.
'use strict';
const count=()=>{
const N=21,M=1<<20,F=M-1, D=new Float64Array(20*M);
const get=(v)=>31-Math.clz32(v);
let out=[];
for(const [c,d] of [[1,1],[-1,1],[1,-1],[-1,-1]]){
 let S=Array.from({length:N},(_,v)=>Array.from({length:N},(_,w)=>{
 if(v===w)return 0;
 let j=(Math.floor(w/7)-Math.floor(v/7)+3)%3,x=(w%7-v%7+7)%7;
 const chi = x=>[1,2,4].includes(x);
 const t=x=>x===0?1:chi(x)?c:d;
 return j===0?(chi(x)?1:-1):j===1?t(x):-t((7-x)%7);
 }));
 let mask=S.map(row=>row.slice(1).reduce((u,a,i)=>a===1?u|(1<<i):u,0));
 D.fill(0);
 for(let cc=mask[0];cc;cc&=cc-1){let z=cc&-cc; D[20*z+get(z)]=1;}
 let h=0;
 for(let m=1;m<F;m++){
  for(let pp=m;pp;pp&=pp-1){let v=get(pp&-pp),w=D[m*20+v];if(!w) continue;
   if(!Number.isSafeInteger(w))throw Error("unsafe");
   for(let qq=mask[v+1]&~m;qq;qq&=qq-1){let z=qq&-qq;D[20*(m|z)+get(z)]+=w;}
  }
 }
 for(let j=0;j<20;j++){if(!Number.isSafeInteger(D[20*F+j]))throw Error("unsafe");h+=D[20*F+j];}
 if(!Number.isSafeInteger(h*21))throw Error("unsafe");
 out.push({c,d,h,h21:21*h});
}
return out};
const loop=(c,d)=>{
const N=21;
const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a};
const Q=(a,b=1n)=>{let g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g]};
const add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]);
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
const neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b));
const scale=(a,n,m=1n)=>mul(a,[n,m]);
const div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);let z=[0n,1n],o=[1n,1n];
let op=(u,v)=> (u%7+v%7)%7+7*((Math.floor(u/7)+Math.floor(v/7))%3);
let negv=u=>(7-u%7)%7+7*((3-Math.floor(u/7))%3);
let A=Array.from({length:N},(_,j)=>{let y=Math.floor(j/7), b=j%7,chi=x=>[1,2,4].includes(x),t=x=>x===0?1:chi(x)?c:d;return Q(BigInt(j===0?0:y===0?(chi(b)?1:-1):y===1?t(b):-t((7-b)%7)),21n)});
let opv=(f,g)=>f.map((_,j)=>f.reduce((s,a,k)=>add(s,mul(a,g[op(j,negv(k))])),z));
let AA=opv(A,A), I=A.map((_,i)=>i===0?o:z);
function solve(row){
 let M=row.map((_,i)=>[...row.map((_,j)=>row[op(j,negv(i))]),I[i]]),det=o;
 for(let i=0;i<N;i++){
  let j=i;while(j<N&&M[j][i][0]===0n)j++;
  if(j===N)throw Error("singular");
  if(j!==i){[M[i],M[j]]=[M[j],M[i]];det=neg(det);}
  let pivot=M[i][i];det=mul(det,pivot);for(let b=i;b<=N;b++)M[i][b]=div(M[i][b],pivot);
  for(let r=0;r<N;r++)if(r!==i){let s=M[r][i];if(s[0]!==0n)for(let b=i;b<=N;b++)M[r][b]=sub(M[r][b],mul(s,M[i][b]));}
 }
 const inv=I.map((_,j)=>M[negv(j)][N]);const check=opv(row,inv);
 if(check.some((x,j)=>x[0]!==I[j][0]||x[1]!==I[j][1]))throw Error("inverse check");
 return {inv,det};
}
let plus=solve(AA.map((q,j)=>add(I[j],q))),minus=solve(AA.map((q,j)=>sub(I[j],q)));
let G=plus.inv.map((q,j)=>sub(q,I[j])),H=minus.inv.map((q,j)=>sub(q,I[j])),O=opv(A,minus.inv);
let loop=scale(add(sub(scale(mul(G[0],H[0]),2n),scale(mul(G[0],G[0]),3n,2n)),G.reduce((acc,g,j)=>add(acc,mul(g,sub(sub(mul(H[j],H[j]),mul(O[j],O[j])),scale(mul(g,g),2n,3n)))),z)),21n);
let D1=scale(sub(G[0],H[0]),21n), D2=scale(add(sub(G[0],H[0]),sub(opv(G,G)[0],opv(H,H)[0])),42n);
let saddle=scale(sub(add(D2,mul(D1,D1)),D1),1n,42n);
let rhoSq=div(minus.det,plus.det),factor=add(add(o,loop),saddle),predSq=mul(rhoSq,mul(factor,factor));
if(factor[0]<=0n)throw Error("negative predictor");
let fig=scale(sub(scale(mul(G[0],H[0]),2n),scale(mul(G[0],G[0]),3n,2n)),21n);let combine=(...parts)=>{let t=parts.reduce(add,o);if(t[0]<=0n)throw Error("nonpositive prediction");return mul(rhoSq,mul(t,t));};
return {rhoSq,predSq,loop,saddle,fig,figSq:combine(fig,saddle),loopSq:combine(loop)};
};
const cases=count().map(a=>({...a,...loop(a.c,a.d)}));
const order=(k)=>[...cases].sort((a,b)=>{const l=a[k][0]*b[k][1],r=b[k][0]*a[k][1];return l<r?-1:l>r?1:0;}).map(x=>cases.indexOf(x));
const horder=[...cases].sort((a,b)=>a.h21-b.h21).map(x=>cases.indexOf(x));
const assert=require('node:assert/strict');
assert.deepEqual(cases.map(x=>x.h21),[122621733302733,123341961886353,123156134945235,123180843548259]);
assert.deepEqual(horder,[0,2,3,1]);
assert.deepEqual(order('rhoSq'),[1,3,2,0]);
assert.deepEqual(order('predSq'),horder);
assert.deepEqual(order('loopSq'),horder);
assert.deepEqual(order('figSq'),[2,3,1,0]);
let decimal=x=>Number(x[0])/Number(x[1]);
for(const x of cases)console.log(JSON.stringify({c:x.c,d:x.d,h:x.h21,rho:Math.sqrt(decimal(x.rhoSq)),corrected:Math.sqrt(decimal(x.predSq)),figureOnly:Math.sqrt(decimal(x.figSq)),loop:decimal(x.loop),theta:decimal(x.loop)-decimal(x.fig),saddle:decimal(x.saddle)}));
