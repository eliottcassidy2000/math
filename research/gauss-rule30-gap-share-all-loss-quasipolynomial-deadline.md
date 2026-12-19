# An all-loss deadline for Rule 30 gap-share quasipolynomials

The [two-pole gap-share result](https://github.com/eliottcassidy2000/math/blob/3e58928be48f7f396d39c141b5f169b2a679f5ad/research/rule30-gap-share-all-laurent-orders-two-poles.md) proves that the Laurent coefficient at degree 3b+39−K is eventually quasipolynomial in exact slack b. Here is one uniform finite deadline: **at every loss K, the residue-class polynomials are valid for every b≥4K+1**. The same deadline covers the whole top K+1 band. This is an upper bound for stabilization, not a claim it is always attained.

Write f_K(u) for the coefficient-generating series. Define A=1+floor(K/4) and B=0 for K<3, otherwise B=1+floor((K−3)/2). The concrete assertion behind the deadline is

    deg [(1−u²)^A (1+u²)^B f_K(u)] ≤ 4K+2A+2B.

The previous pole result alone did not bound the degree of the finite polynomial head. From this inequality, the polynomial part of f_K at infinity has degree at most 4K. Its remaining proper rational part is a sum of partial fractions at fourth roots of unity; their Taylor coefficients are polynomials on slack residues mod four starting at b=0, by the binomial coefficient formula. This proves the deadline.

## A slack potential after summing zero-loss walks

Use the signed gap atoms and continuation grade of the two-pole construction. Expand only the zero-loss part first. Condense its components into a DAG; the two cyclic components have inverse blocks (I−T_0(u))⁻¹ with denominators 1−u² and 1+u². Replace a visit entering at vertex a and exiting at b by its appropriate adjugate entry divided by that denominator. Acyclic singleton visits have only the identity. Do not replace the four-state component by an unsigned simple cycle: its adjugate really has terms as large as u⁶.

For a nonzero cofactor term, charge adjusted degree h equal to its ordinary u degree minus two, which accounts for the denominator of that visit. For the ordinary arc after it, add the slack s and charge four times its loss d. A terminal has no slack. Use the leading loss only for each fixed signed atom and slack: every other nonzero Laurent order of that same atom has larger loss, so gives no larger adjusted score. Likewise only the leading nonzero terminal loss is needed. A zero arc inside its own cyclic component has already been resummed; a positive-loss edge always ends the current zero-loss visit.

The graph certificate below finds a potential D with D(root)=0, at every reachable arc:

    D(next) ≥ D(entry)+h+s−4d,

and at every reachable terminal D(entry)+h−4d≤0. The maximum terminal value is exactly zero. It is an integer check on 2,573 reachable states of the 4,531-state transfer. Summing these inequalities along any loss-K term proves that its rational degree at infinity is at most 4K: each cofactor degree minus its denominator degree has been charged once, and every loss used in the equality totals K. For fixed K this is a finite sum over compressed walks, since positive edges consume loss and the zero-loss condensation is acyclic. Cancellations can only lower degree. Clearing the known denominator proves the assertion above.

For scale, direct convolution at K=16 gives actual numerator degree 35 for the denominator of degree 24, so its polynomial head has degree 11. This illustrates that the 4K certificate is deliberately a uniform upper bound rather than an exact onset formula. The finite alternating-center strip is the only system studied here; nothing about the actual Rule 30 singleton center is assumed or deduced.

Archive three-way comparison: [the signed atom proof](https://github.com/eliottcassidy2000/math/blob/35e80a46444f13a48a7175e3c1643725ecb99559/research/rule30-elapsed-share-all-budget-exact-onset-via-signed-atoms.md) supplies the continuation-grade method at Laurent infinity; [the Hermite-like residue split in Rule 150](https://github.com/eliottcassidy2000/math/blob/800a138481ce45265cda281ea7036a9f09386e9f/research/gauss-rule150-exact-center-discrepancy.md) keeps phase and scale separate; [the distinct Gilbreath carry tolls](https://github.com/eliottcassidy2000/math/commit/9a86317e32e5ff29c5d91729d74f2d96b4b1fc81) remind us that reaching the same state need not settle accumulated cost. Here the missing datum was not a third finite pole, but the degree at infinity.

## Standalone exact potential replay

~~~js


function fullGapGraph(w){
 const N=1<<w,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M;
 const marks=new Int32Array(N),buf=new Uint32Array(N);let stamp=0;
 function step(S,b){
  stamp++;let n=0;
  for(let i=0;i<S.length;i++){
   const s=S[i];if((s&1)!==b)continue;const x=F(s,0,0),y=F(s,0,1);
   for(const z of [F(x,1,0),F(x,1,1),F(y,1,0),F(y,1,1)])if(marks[z]!==stamp){marks[z]=stamp;buf[n++]=z;}
  }
  return buf.slice(0,n).sort();
 }
 
const least=step(Uint32Array.from({length:N},(_,i)=>i),1);
function key(S){let a=0,b=0;for(let i=0;i<S.length;i++){a=(a+Math.imul(S[i]+1,2654435761^(i<<4)))|0;b=Math.imul(31,b)^S[i];}return S.length+":"+a+":"+b;}
const Q=[least],seen=new Map([[key(least),[0]]]),E=[];
for(let i=0;i<Q.length;i++){
 let S=Q[i];E[i]=[];
 for(let gap=1;gap<=4;gap++){
  S=step(S,0);const R=step(S,1);if(!R.length){E[i].push(-1);continue;}
  const k=key(R),a=seen.get(k)??[];let z=a.find(u=>R.every((v,j)=>v===Q[u][j]));
  if(z===undefined){z=Q.length;Q.push(R);a.push(z);seen.set(k,a);}
  E[i].push(z);
 }
}
return E;
}
function gapPot(E,W){
 const P=new Int32Array(E.length);
 for(let i=0;i<E.length;i++){let hit=false;
  for(let u=0;u<E.length;u++)for(let g=0;g<4;g++){const v=E[u][g];if(v>=0&&P[v]<P[u]+W[g]){P[v]=P[u]+W[g];hit=true;}}
  if(!hit)return P;
 }
 throw Error("positive cycle");
}
function critical(E){
 const C=[2813,1548,2109,2620],pred=new Map(C.map((x,i)=>[x,[3,4,1,1][i]]));
 const is=(a,g)=>pred.get(a)===g;
 return {C,pred,is};
}
function atomTable(E,W){
 const P=gapPot(E,W),C=critical(E);
 const Z=E.map((r,a)=>r.flatMap((v,g)=>v>=0&&P[v]===P[a]+W[g]?[[v,g+1]]:[]));
 const A=E.map((r,a)=>r.flatMap((v,g)=>v>=0&&P[v]>P[a]+W[g]?[[v,P[v]-P[a]-W[g]]]:[]));
 const I=1+Math.max(...A.flatMap(row=>row.map(x=>x[1]))),D=new Int32Array(E.length*4).fill(-1),V=new Uint8Array(D.length);
 function deep(a,k){const p=a*4+k;if(D[p]>=0)return D[p];if(V[p])throw Error("cycle");
  V[p]=1;let m=0;for(const [v,g] of Z[a]){const l=C.is(a,g)?k+1:0;if(l<4)m=Math.max(m,1+deep(v,l));}
  V[p]=0;return D[p]=m;
 }
 const H=Math.max(...E.map((_,a)=>deep(a,0)));
 const T=[],F=[];
 for(let a=0;a<E.length;a++){
  let X=new Map([[a,1n]]),recent=[],S=new Map(),G=[],F0=[];
  for(let j=0;j<=H+4;j++){
   const M=new Map();let n=0n;
   for(const [v,b] of X){n+=b;for(const [i,s] of A[v]){const k=i*I+s;M.set(k,(M.get(k)??0n)+b);}}
   G.push(n-(j>=4?F0[j-4]:0n));F0.push(n);
   let prev=recent[j%4]??new Map();recent[j%4]=M;
   for(const [k,v] of M){let d=v-(prev.get(k)??0n);if(d){if(!S.has(k))S.set(k,[]);S.get(k).push([j+1-4,d]);}}
   for(const [k,v] of prev)if(!M.has(k)&&v){if(!S.has(k))S.set(k,[]);S.get(k).push([j+1-4,-v]);}
   const Y=new Map();for(const [v,b] of X)for(const [i] of Z[v])Y.set(i,(Y.get(i)??0n)+b);X=Y;
  }
  let k=G.findLastIndex(v=>v!==0n);
  F.push(G.flatMap((v,i)=>v!==0n?[[i-4,v]]:[]));
  T.push([...S].map(([k,v])=>[Math.floor(k/I),k%I,v]));
 }
 return {H,T,F};
}


function pairBasis(A,x,y){
 const {T,F}=A;
 function plus(X,Y,shift=0n,c=1n){
   const Q=new Map(X??[]);
   for(const [d,k] of Y??[]){const e=d+Number(shift);Q.set(e,(Q.get(e)??0n)+c*k);}
   return [...Q].filter(([d,k])=>k).sort((a,b)=>a[0]-b[0]);
 }
 const K=T.map(R=>new Map(R.map(([v,s,P])=>[v+":"+s,P])));
 for(const [k,P] of K[y])K[x].set(k,plus(K[x].get(k),P,1n));
 for(const M of K)for(const [k,P] of M)if(k.startsWith(x+":")){
  const q=y+k.slice(k.indexOf(":"));M.set(q,plus(M.get(q),P,1n,-1n));
 }
 return {T:K.map(M=>[...M].filter(([,P])=>P.length).map(([k,P])=>[...k.split(":").map(Number),P])),F:F.map((P,i)=>i===x?plus(P,F[y],1n):P)};
}
function lead(A){return {T:A.T.map(R=>R.map(([v,s,P])=>[v,s,...P.at(-1)])),F:A.F.map(P=>P.at(-1)??[-1000000,0n])};}
function coBound(A,L,num){
 let T=A.T,F=A.F,C=Int32Array.from(F,e=>e[0]);let pass;
 for(let j=0;j<L;j++){
  let q=false;
  for(let i=0;i<T.length;i++)for(const [v,s,d] of T[i])if(C[i]<C[v]+d-num*s){C[i]=C[v]+d-num*s;q=true;}
  if(!q){pass=j;break;}
 }
 return {C,pass};
}

function SCC(E){
 let j=0,ix=new Int32Array(E.length).fill(-1),low=new Int32Array(E.length),on=new Uint8Array(E.length),S=[],N=[];
 function dfs(a){
  ix[a]=low[a]=j++;S.push(a);on[a]=1;
  for(const b of E[a])if(b>=0){if(ix[b]===-1){dfs(b);low[a]=Math.min(low[a],low[b]);}else if(on[b])low[a]=Math.min(low[a],ix[b]);}
  if(low[a]===ix[a]){let L=[];for(;;){const b=S.pop();on[b]=0;L.push(b);if(b===a)break;}N.push(L);}
 }
 for(let a=0;a<E.length;a++)if(ix[a]===-1)dfs(a);
 return N.filter(L=>L.length>1||E[L[0]].includes(L[0]));
}

function lossGraph(A){
 const Q=coBound(lead(A),20,3).C;
 return {C:Q,T:A.T.map((r,a)=>r.map(([v,s,p])=>[v,s,Q[a]-Q[v]+3*s-p.at(-1)[0],-p.at(-1)[1]])),F:A.F.map((r,a)=>Q[a]-(r.at(-1)?.[0]??-1000000))};
}
function termLosses(A,C,K){
 return A.T.map((R,a)=>R.flatMap(([b,s,P])=>{
  const M=new Map();
  for(const [u,c] of P)for(let z=C[a]-C[b]+3*s-u;z<=K;z+=4)M.set(z,(M.get(z)??0n)-c);
  return [...M].filter(z=>z[1]).map(([d,v])=>[b,s,d,v]);
 }));
}


function cofactor(R,C,Q){
 const out=new Map();
 function f(i,L,d,c){if(i===R.length){out.set(d,(out.get(d)??0n)+c);return;}
  const a=R[i];
  for(let j=0;j<L.length;j++){const b=L[j],U=a===b?[[0,1n]]:[];
   for(const [v,s,h,w] of Q[a])if(v===b&&h===0)U.push([s,-w]);
   for(const [e,w] of U)f(i+1,L.filter((_,k)=>k!==j),d+e,c*w*(j%2?-1n:1n));
  }
 }
 f(0,C,0,1n);return [...out].filter(([,v])=>v);
}
const E=fullGapGraph(21), A=pairBasis(atomTable(E,[-1,-1,3,-1]),1548,3104), Y=lossGraph(A);
const CC=SCC(Y.T.map(R=>R.filter(x=>x[2]===0).map(x=>x[0]))).sort((a,b)=>a.length-b.length);
const Q=termLosses(A,Y.C,0);
const kind=new Map();for(let j=0;j<CC.length;j++)for(const a of CC[j])kind.set(a,j);
const routes=Array.from({length:E.length},(_,a)=>{
 if(!kind.has(a))return [[a,0]];
 const S=CC[kind.get(a)];
 return S.flatMap(b=>{
  const m=cofactor(S.filter(x=>x!==b),S.filter(x=>x!==a),Q);
  return m.length?[[b,Math.max(...m.map(e=>e[0]))-2]]:[];
 });
});
const T=routes.map(R=>R.flatMap(([a,h])=>Y.T[a].filter(([b,s,d])=>d||!kind.has(a)||kind.get(a)!==kind.get(b)).map(([b,s,d])=>[b,h+s-4*d])));
const terminal=routes.map(R=>Math.max(...R.map(([a,h])=>h-4*Y.F[a])));
const D=new Float64Array(E.length).fill(-Infinity);D[0]=0;
let iterations=0;
for(;iterations<E.length;iterations++){let changed=false;
 for(let a=0;a<E.length;a++)if(Number.isFinite(D[a]))for(const [b,w] of T[a])if(D[b]<D[a]+w){D[b]=D[a]+w;changed=true;}
 if(!changed)break;
}
const beta=Math.max(...terminal.map((v,a)=>v+D[a]));
if(iterations>=E.length||beta!==0||D[0]!==0||CC.length!==2)throw Error(JSON.stringify({beta,iterations,CC}));
for(let a=0;a<E.length;a++)if(Number.isFinite(D[a])){
 if(D[a]+terminal[a]>0||T[a].some(([b,w])=>D[b]<D[a]+w))throw Error("potential");
}
console.log(JSON.stringify({states:E.length,reachable:D.filter(Number.isFinite).length,iterations,beta,CC}));

~~~
