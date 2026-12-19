# Every gap-share Laurent order is eventually quasipolynomial: the two-pole law

The [two-state basis](https://github.com/eliottcassidy2000/math/blob/58a22c93494e78b8a7c887cfb0875ce44d37286d/research/rule30-gap-share-all-budget-onset-by-two-state-basis.md) solves the onset and [Euler's fourteen-order replay](https://github.com/eliottcassidy2000/math/blob/f36a63ae25f57a6769e7f5af495143489d7067f2/research/rule30-gap-share-fourteen-laurent-orders-all-budgets.md) finds polynomial behavior deeper down. Here this extends to **every Laurent order** with an exact degree law for each band.

Let f_K(u) be the generating series over exact slack b of the coefficient at ordinary Laurent degree **3b+39−K**. It is rational, with no finite poles except at u=±1 and u=±i. At ±1 the pole order is at most 1+floor(K/4); at ±i there is no pole for K<3, and otherwise the order is at most 1+floor((K−3)/2). Consequently all orders in the top K+1 band are eventually polynomial on classes modulo four. The **exact maximum degree** anywhere in that band is

    max(floor(K/4), floor((K−3)/2)).

For even greater precision, the leading polar values on two sharp rays are

    lim_(u→±1) (1−u²)^(j+1) f_(4j)(u) = 1,
    lim_(u→i)  (1+u²)^(j+1) f_(3+2j)(u) = −4·(−i)^j,

for every j≥0. At −i the second formula is conjugated. These statements price Laurent coefficients of the finite strip, not the behavior of the actual center.

## Separate the two pole-bearing components

Use the conjugated signed atoms from the onset proof and its continuation grade C(a). In a transition from a to v with exact added slack s and atom Laurent degree d, write its **loss** as C(a)−C(v)+3s−d. This is nonnegative. For a terminal term at degree d write loss C(a)−d. Put a variable y on loss and u on slack. Because C(0)=39, the coefficient of y^K in the total transfer is exactly f_K(u). For each fixed loss, a Laurent atom contributes polynomial entries in u; its denominator 1−z⁻⁴ simply contributes additional loss in steps of four.

At loss zero the signed transfer has only two cyclic strongly connected components. The exact certificate gives:

| Component size | det(I minus its zero-loss transfer) | least loss entering from the root | least loss exiting to a terminal | least positive return loss |
|---:|---|---:|---:|---:|
|1|1−u²|0|0|4|
|4|1+u²|3|0|2|

Return loss includes a positive internal edge or a departure and re-entry; arbitrary zero-loss paths inside the component are free. The replay checks positive Laurent terms of losses up to four, not merely positive **leading** edges, so a subleading atom cannot invalidate the return bound. Minimum-entry and terminal distances are elementary nonnegative shortest-path tests. The two determinant factors are simple at their respective roots. All other zero-loss components are acyclic.

Expanding by positive-loss segments shows that a pole at a given root can be picked up only at visits to its bearing component. A visit uses one simple pole from the zero-loss resolvent; another visit requires the indicated return loss. This proves the upper pole orders. A polynomial part of the rational function only affects finitely many budgets, so it proves the degree bounds as well.

## Sharpness at every depth from two low-order polar tests

Work locally at a root. Eliminate all regular states, including the other bearing component, by formal matrix inversion in y; the inverted constant block is regular at that root. In the bearing component, the zero-loss matrix deficit has a simple determinant zero, so all but one direction can likewise be eliminated through a regular minor. The singular scalar contribution takes the form

    y^a · (A(u)+O(y)) / [p(u) − y^e λ(u) + O(y^(e+1))],

plus terms regular at the root. Here p is 1−u² or 1+u² (absorb the regular unit), a is the entry bound 0 or 3, and e is the return bound 4 or 2 from the table. Specifically, no correction of loss below e can enter the denominator, because it would be a forbidden positive return in that component. The numerator cannot start before a. At loss a+ej, after multiplying by p^(j+1) and evaluating at the root, only the lowest numerator and j lowest returns can contribute. The value is A(root)·λ(root)^j. Both constants can therefore be read from the first two polar coefficients.

The small-band exact replay uses two stride-four differences and a 17-cost recurrence window to certify the relevant coefficients at every budget. At loss 0 the sequence is 1 at even slack and 0 at odd slack, giving A(±1)=1. The slopes by residue at loss 4 are (2,0,2,0), giving (1−u²)² f₄ at ±1 equal to 1, hence λ(±1)=1. At loss 3 the stable constants are (−1,0,7,0), which give (1+u²)f₃ at i equal to −4. At loss 5 the slopes are (2,8,2,−8), giving (1+u²)² f₅ at i equal to 4i and hence λ(i)=−i. To convert a stable residue constant or slope to its polar value, evaluate the four residue terms over denominator (1−u⁴) or (1−u⁴)², then divide by the other factor's value (2 or 4). The displayed leading polar values follow and never vanish. For any band depth K, choose the last sharp order on each ray not exceeding K. This attains the maximum of the two degree bounds, proving the exact law.

Archive connections: the [finite signed atom onset](https://github.com/eliottcassidy2000/math/blob/35e80a46444f13a48a7175e3c1643725ecb99559/research/rule30-elapsed-share-all-budget-exact-onset-via-signed-atoms.md) suggests resumming zero-loss paths before tracking magnitude; [marked clock phase defects](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) suggest separating the two phase-bearing components; [Rule 150's joint valuation law](https://github.com/eliottcassidy2000/math/blob/b3d8972d9b2887c05c6df679d95487e16a8d3b2d/research/rule150-whole-language-periods-and-exact-lag-densities.md) separates the odd/even effects without conflating marginal recurrence with joint state.

## Node replay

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
function excursion(E,W){
 const {C,is}=critical(E), F=new Set(C),P=gapPot(E,W),base=E.length+1;
 const ans=[];
 for(const root of C){
  const M=E.length,D=new Int32Array(M).fill(1<<28),Par=Array(M),seen=new Uint8Array(M);let best=1<<28,R=null;
  const relax=(a,g,D0)=>{
   const b=E[a][g-1];if(b<0)return;
   const d=D0+base*(P[b]-P[a]-W[g-1])+1;
   if(F.has(b)){if(d<best){best=d;R=[a,b,g];}return;}
   if(d<D[b]){D[b]=d;Par[b]=[a,g];}
  };
  for(let g=1;g<=4;g++)if(!is(root,g))relax(root,g,0);
  for(;;){
   let a=-1,d=best;for(let i=0;i<M;i++)if(!seen[i]&&D[i]<d){d=D[i];a=i;}
   if(a<0)break;
   seen[a]=1;
   for(let g=1;g<=4;g++)relax(a,g,d);
  }
  if(R){let [a,b,g]=R,word=[g];while(a!==root){let [i,j]=Par[a];word.push(j);a=i;}ans.push({root,end:b,slack:Math.floor(best/base),word:word.reverse().join("")});}
 }
 return ans;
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

function band(A,B,num,lo){
 const H=lead(A), p=coBound(H,500,num), C=p.C,top=C[0],K=top-lo,V=C.length;
 if(p.pass===undefined)throw Error("no potential");
 function expand(r){
   if(!r.length)return [];const Q=new Map(),m=r.at(-1)[0]-K;
   for(const [d,c] of r)if(d>=m)for(let j=d;j>=m;j-=4)Q.set(j,(Q.get(j)??0n)-c);
   return [...Q].filter(z=>z[1]);
 }
 const T=A.T.map(R=>R.map(([v,s,Q])=>[v,s,expand(Q)])),F=A.F.map(expand);
 const L=Array.from({length:B+1},()=>new Map);L[0].set(0,1n);const out=[];
 for(let b=0;b<=B;b++){
  const X=L[b],U=new Map();
  for(const [k,v] of X)if(v){
   const a=Math.floor(k/(K+1)),d=top-C[a]-k%(K+1);
   for(const [e,y] of F[a])if(d+e>=lo)U.set(d+e,(U.get(d+e)??0n)+v*y);
   for(const [j,s,R] of T[a])if(b+s<=B)for(const [e,y] of R){const h=d+e-num*s;if(h+C[j]<lo)continue;const t=j*(K+1)+top-C[j]-h;L[b+s].set(t,(L[b+s].get(t)??0n)+v*y);}
  }
  for(const [k,v] of X)if(!v)X.delete(k);
  out.push([...U].filter(x=>x[1]).sort((x,y)=>y[0]-x[0]).map(([u,y])=>[u,String(y)]));
 }
 return {L,out,top,K,pass:p.pass,maxslack:Math.max(...A.T.flatMap(r=>r.map(x=>x[1])))};
}
function delta(L){
 return L.slice(2).map((Z,i)=>{let Y=new Map(L[i]);for(const [k,v] of Z)Y.set(k,(Y.get(k)??0n)+v);for(const [k,v] of Y)if(!v)Y.delete(k);return Y;});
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
function lossDistances(T,starts){
 const p=new Int32Array(T.length).fill(10000000),todo=[],flag=new Uint8Array(T.length);
 for(const a of starts){p[a]=0;todo.push(a);flag[a]=1;}
 for(let i=0;i<todo.length;i++){const a=todo[i];flag[a]=0;
  for(const [b,,d] of T[a])if(p[b]>p[a]+d){
   p[b]=p[a]+d;if(!flag[b]){flag[b]=1;todo.push(b);}
  }
 }
 return p;
}

function termLosses(A,C,K){
 return A.T.map((R,a)=>R.flatMap(([b,s,P])=>{
  const M=new Map();
  for(const [u,c] of P)for(let z=C[a]-C[b]+3*s-u;z<=K;z+=4)M.set(z,(M.get(z)??0n)-c);
  return [...M].filter(z=>z[1]).map(([d,v])=>[b,s,d,v]);
 }));
}

function det(C,Q){
 const M=new Map(),n=C.length;
 function f(i,J,d,s){if(i===n){M.set(d,(M.get(d)??0n)+s);return;}
  for(let j=0;j<n;j++)if(!J.includes(j)){
   const a=C[i],b=C[j],L=i===j?[[0,1n]]:[];
   for(const [v,e,h,w] of Q[a])if(v===b&&h===0)L.push([e,-w]);
   for(const [q,w] of L)f(i+1,[...J,j],d+q,s*w*(J.filter(k=>k>j).length%2?-1n:1n));
  }
 }f(0,[],0,1n);
 return [...M].filter(e=>e[1]).sort((x,y)=>x[0]-y[0]).map(([d,c])=>[d,String(c)]);
}
const E=fullGapGraph(21),A=pairBasis(atomTable(E,[-1,-1,3,-1]),1548,3104),Y=lossGraph(A);
const S=termLosses(A,Y.C,4),rev=E.map(()=>[]);
for(let a=0;a<Y.T.length;a++)for(const [b,s,d] of Y.T[a])rev[b].push([a,s,d]);
const CC=SCC(Y.T.map(R=>R.filter(x=>x[2]===0).map(z=>z[0]))).sort((a,b)=>a.length-b.length);
const R=lossDistances(Y.T,[0]),data=[];
for(const Q of CC){
 let ret=10000;const V=new Set(Q),L=lossDistances(rev,Q),F=lossDistances(Y.T,Q);
 for(const a of Q)for(const [b,_,d] of S[a])if(d>0||!V.has(b))ret=Math.min(ret,d+L[b]);
 data.push([Q.length,det(Q,S),Math.min(...Q.map(a=>R[a])),Math.min(...F.map((d,a)=>d+Y.F[a])),ret]);
}
if(JSON.stringify(data)!=="[[1,[[0,\"1\"],[2,\"-1\"]],0,0,4],[4,[[0,\"1\"],[2,\"1\"]],3,0,2]]")throw Error(JSON.stringify(data));
const X=band(A,31,3,34);
function diff(a,b){let M=new Map(a);for(const [k,v] of b)M.set(k,(M.get(k)??0n)-v);for(const [k,v] of M)if(!v)M.delete(k);return M;}
let L=X.L;for(let i=0;i<2;i++)L=L.slice(4).map((a,b)=>diff(a,L[b]));
if(L.slice(5,22).some(x=>x.size))throw Error("band recurrence");
const h=(b,d)=>BigInt(X.out[b].find(([e])=>e===d)?.[1]??0);
const a=Array.from({length:4},(_,i)=>String(h(12+i,36)));
const b=Array.from({length:4},(_,i)=>String(h(16+i,35)-h(12+i,35)));
const c=Array.from({length:4},(_,i)=>String(h(16+i,34)-h(12+i,34)));
if(a.join()!=="-1,0,7,0"||b.join()!=="2,0,2,0"||c.join()!=="2,8,2,-8")throw Error("polar residues");
console.log(JSON.stringify({data,a,b,c}));
~~~
