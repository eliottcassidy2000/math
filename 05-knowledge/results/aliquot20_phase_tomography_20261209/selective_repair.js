'use strict';
const assert=require('node:assert/strict');
function test(n){
 const ar=[],N=1<<((n-1)*(n-2)/2),M=N-1,id=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){id[i][j]=ar.length;ar.push([i,j]);}
 const perm=ar.map(([a,b])=>id[n-1-b][n-1-a]);
 const R=x=>perm.reduce((v,j,i)=>v|((x>>i&1)<<j),0);
 const q=Array.from({length:N},(_,x)=>Math.min(x,M^x,R(x),M^R(x)));
 const t=new Int32Array(N).fill(-1);
 const adj=(x,i,j)=>i<j?(j===i+1?1:((x>>id[i][j])&1)):1-adj(x,j,i);
 let nodes=0;
 for(let x=0;x<N;x++)if(t[x]<0){
  const lab=nodes++;
  function walk(p,mask){
   if(p.length===n){let w=0;for(let k=0;k<ar.length;k++){const [i,j]=ar[k];w|=(adj(x,p[i],p[j])<<k);}
    t[w]=t[R(w)]=lab;return;
   }
   for(let i=0;i<n;i++)if(!(mask>>i&1)&&(!p.length||adj(x,p.at(-1),i))){
    p.push(i);walk(p,mask|(1<<i));p.pop();
   }
  }
  walk([],0);
 }
 const jj=new Map(),j=q.map((v,x)=>{const s=v+":"+t[x];if(!jj.has(s))jj.set(s,jj.size);return jj.get(s);});

 return {q,t,j,J:jj.size,N,M};
}

function clock(n){
 const {j,J,N,M}=test(n), H=[];let w=4;
 for(let i=0;i<N;i++){H.push(j[w]);w=(9*w-21)&M;}
 return {j,J,N,M,H};
}

const parity=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1;};
function graphs(n){
 const {H,N,J,M}=clock(n), A=Array.from({length:2*J},()=>[]);
 const E=H.map((u,i)=>[2*u,2*J+H[(i+N/4)&M],i]);
 // Use compact row IDs for the coarse component search.
 for(let i=0;i<N;i++){const [u,v]=E[i];A[u/2].push(i);A[v-J].push(i);}
 const seen=new Set(), O=[];
 for(let x=0;x<2*J;x++)if(!seen.has(x)&&A[x].length){
  const V=[x], F=new Set();seen.add(x);
  for(const y of V)for(const e of A[y]){
   F.add(e);const [u,v]=E[e],z=(u/2===y)?v-J:u/2;
   if(!seen.has(z)){seen.add(z);V.push(z);}
  }
  O.push(Array.from(F,i=>E[i]));
 }
 return O;
}
function forests(E){
 const P=new Map();function root(x){if(!P.has(x))P.set(x,x);while(P.get(x)!==x){P.set(x,P.get(P.get(x)));x=P.get(x);}return x;}
 const forest=[],chord=[];
 for(const e of E){const a=root(e[0]),b=root(e[1]);
  if(a===b)chord.push(e);else{P.set(a,b);forest.push(e);}
 }
 return {forest,chord};
}
function palPlan(E,mask){
 let F=E.slice(),calibration=[];
 const L=[...new Set(E.map(e=>e[0]))];
 let beta=forests(F).chord.length;
 for(const x of L){
  if(beta===0)break;
  const ids=F.filter(e=>e[0]===x&&parity(e[2]&mask)).map(e=>e[2]);
  if(!ids.length)continue;
  const G=F.map(e=>e[0]===x&&parity(e[2]&mask)?[x+1,e[1],e[2]]:e);
  let g=forests(G).chord.length;
  if(g<beta){assert.equal(g,beta-1); F=G;beta=g;calibration.push({x,ids});}
 }
 const {forest,chord}=forests(F);
 return {calibration,forest,chord,F};
}
function oneBit(E){
 const want=forests(E).chord.length;
 if(!want)return [];
 const picked=[], used=new Set();
 function loop(k){
  if(picked.length===want){
   const S=new Set(picked.map(e=>e[2]));
   return forests(E.filter(e=>!S.has(e[2]))).chord.length===0?picked.slice():null;
  }
  for(let i=k;i<E.length;i++){
   const e=E[i];if(used.has(e[0]))continue;
   picked.push(e);used.add(e[0]);const r=loop(i+1);if(r)return r;
   picked.pop();used.delete(e[0]);
  }
  return null;
 }
 return loop(0);
}
function histogram(E,get){
 const b=new Map();
 for(const [u,v,i] of E){b.set(u,(b.get(u)||0)+get(i));b.set(v,(b.get(v)||0)-get(i));}
 return b;
}
function support(E,b){
 const V=[...new Set(E.flatMap(e=>[e[0],e[1]]))], U=new Set(E.map(e=>e[0]));
 const idx=new Map(V.map((v,i)=>[v,i])), S=V.length,T=S+1;
 const C=Array.from({length:T+1},()=>Array(T+1).fill(0));
 let total=0;
 for(const u of U){const m=b.get(u)||0;total+=m;C[S][idx.get(u)]=m;}
 for(const v of V)if(!U.has(v))C[idx.get(v)][T]=-(b.get(v)||0);
 for(const [u,v] of E)C[idx.get(u)][idx.get(v)]=total+1;
 let flow=0;
 while(true){
  const Q=[S], P=new Int32Array(T+1).fill(-1);P[S]=S;
  for(const i of Q)for(let j=0;j<=T;j++)if(P[j]<0&&C[i][j]>0){P[j]=i;Q.push(j);}
  if(P[T]<0)break;
  let a=Infinity; for(let i=T;i!==S;i=P[i])a=Math.min(a,C[P[i]][i]);
  for(let i=T;i!==S;i=P[i]){C[P[i]][i]-=a;C[i][P[i]]+=a;}flow+=a;
 }
 assert.equal(flow,total); // every input here is a genuine marginal pair
 return E.filter(([u,v])=>{
  const l=idx.get(u),r=idx.get(v),Q=[r],S=new Set(Q);
  for(const x of Q)for(let y=0;y<V.length;y++)if(C[x][y]>0&&!S.has(y)){Q.push(y);S.add(y);}
  return S.has(l);
 });
}
function restore(E,b,plan,get){
 let p=new Map(b), recovered=new Map();
 for(const q of plan.calibration){
  const amount=q.ids.reduce((a,i)=>a+get(i),0);
  p.set(q.x+1,amount);p.set(q.x,(p.get(q.x)||0)-amount);
 }
 for(const [u,v,i] of plan.chord){
  let a=get(i);recovered.set(i,a);p.set(u,(p.get(u)||0)-a);p.set(v,(p.get(v)||0)+a);
 }
 const inc=new Map(),live=new Set();
 for(const e of plan.forest){for(const v of e.slice(0,2)){if(!inc.has(v))inc.set(v,new Set());inc.get(v).add(e);}live.add(e);}
 const Q=[...inc].filter(([,s])=>s.size===1).map(([x])=>x);
 for(const y of Q){
  const list=inc.get(y);if(list.size!==1)continue;
  const e=list.values().next().value,[u,v,i]=e,z=y===u?v:u;
  let a=p.get(y)||0;recovered.set(i,y===u?a:-a);
  p.set(z,(p.get(z)||0)+a);
  list.delete(e);inc.get(z).delete(e);live.delete(e);
  if(inc.get(z).size===1)Q.push(z);
 }
 assert.equal(live.size,0);
 for(const e of E)assert.equal(recovered.get(e[2])||0,get(e[2]));
}
function run(n, mask) {
 let phase=0, beta=0, first=0,last=0,liveSparse=0,queriesSparse=0,querySingle=0, numAcyclic=0, noPulse=0;
 for(const E of graphs(n)){
  phase+=E.length;
  const p=palPlan(E,mask);beta+=forests(E).chord.length;
  first+=p.calibration.length;last+=p.chord.length;
  const direct=oneBit(E);assert(direct);querySingle+=direct.length;if(!direct.length)numAcyclic++;
  const full=i=>1+(i*19%17),b=histogram(E,full);
  restore(E,b,p,full);
  const F=support(E,b);assert.equal(F.length,E.length);
  // Sparse cases are not allowed to tell the support solver which edges are nonzero.
  const get=i=>(i%5===0)?1+(i*19%17):0;
  const sparse=histogram(E,get), S=support(E,sparse), q=palPlan(S,mask);
  liveSparse+=S.length;queriesSparse+=q.calibration.length+q.chord.length;
  restore(E,sparse,q,get);
  // A genuine one-atom-per-component occupancy has no ambiguity at order >=5.
  const one=i=>i===E[0][2]?7:0, oneB=histogram(E,one);
  const T=support(E,oneB), r=palPlan(T,mask);
  noPulse+=r.calibration.length+r.chord.length;
  restore(E,oneB,r,one);
 }
 assert.equal(first+last,beta);assert.equal(querySingle,beta);assert.equal(noPulse,0);
 return {n,phase,beta,first,last,acyclic:numAcyclic,liveSparse,queriesSparse,noPulse};
}
const out=[run(5,34),run(6,34),run(7,66)];
for(const [i,a,b] of [[0,0,0],[1,100,0],[2,3672,168]]){
 assert.equal(out[i].first,a);assert.equal(out[i].last,b);
}
console.log(out);
