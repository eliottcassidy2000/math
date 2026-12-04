# Report then run: two-row Pollock ports and a five-term binary-form obstruction

This rereads §5.2 of [Report-and-Run](https://arxiv.org/abs/2612.03886), specifically its distinction between a certified candidate and the lower bound on an unreported candidate, plus the validity period of an edge cache. The actual transfers here are a lossless port report, an interval where the report can be bypassed, and an exact obstruction to a fixed bank of binary quadratic candidates. None closes either additive conjecture.

## 1. Port reports for Pollock layers

For an allowed row sequence A (with zero padding), a port is an unordered pair of positive row occurrences, repetitions allowed. A diagram at height n fits budget k. Two diagrams one height apart can retain both rows exactly when they share a port. To compute the least number of steps replacing more than k−2 rows, keep for each port the least cost of reaching any diagram with that port at the last height, plus the global least cost. A new diagram has minimum cost among current port reports, or global least cost plus one if taking a reset. Report its cost to all its ports. It is safe to discard all earlier diagrams: the future rule only asks which port is shared, and competing prefixes using the same port cannot be distinguished by that rule. For an individual prescribed source or a mandatory moving pair, enlarge the state rather than reusing this smaller report.

The transition can be expressed without enumerating target diagrams. Old report P can support new report Q at height n iff the multiset union using maximum multiplicities P∨Q has size s≤k and n−sum(P∨Q) lies in (k−s)A. Precompute these residual predicates once. An empty predicate or an already certified interval is respectively the analogue of Done or Found. A missing certificate is not a failure. This is the precise part of the shortest-path analogy: histories with the same adequate state can share their work, with a lower-bound test that says when it is safe to advance.

## 2. Exact results for seven/eight octahedral rows and five tetrahedral rows

Let O_i=(2i³+i)/3. The [two-bound net certificate](../pollock_two_bound_nets_20261204/README.md) gives five-term coverage through L=569180642907431086 except the known finite hole set E (180 holes, C=max E=11579, reproduced in the replay). We extend the [one-row Ferrers rule](../pollock_ferrers_local_moves_20261203/README.md) to preserving **two** positive rows.

For k positive input rows a_i at n, targeting n+d in seven slots, preserving pair (i,j) is possible iff n+d−a_i−a_j belongs to 5O. Within n+d≤L+2 every such residual lies in the certified range, since both rows are positive. If **every** pair is blocked, sum the  C(k,2) residuals. Each row occurs in k−1 pairs, giving
```
(k−2)n/k + d ≤ C.
```
Beyond this ceiling we can “run” without searching over candidate decompositions to decide whether some move exists. Below the ceiling, report from the smallest row a: every other row b must hit the cached hole set at n+d−a−b. Only heights n=e+a+b−d with e in E, a≤b and a+(k−1)b≤n need checking. Then check every pair during recursive enumeration of the remaining rows.

* **Seven positive rows, successor at n+1:** exactly three blocked input diagrams, at n=79,206,505. They are respectively (1,1,1,19,19,19,19), (1,1,1,19,19,19,146), and (1,1,1,1,6,6,489). With at most six slots occupied and at least two positive rows, one can append a unit. The port sweep from height 2 through 506 has minimum reset count **one**, at the forced 79→80 step; suitable choices avoid the particular blocked inputs at 206 and 505. Combining that exact prefix with the safe-run bound and classification gives a coherent seven-slot path from **2 through 569180642907431088** that keeps two positive rows at every step except 79→80. This is a stronger retention statement over that range, not an increase in the best known representation-only bound. The long-end argument is induction, not explicit enumeration up to L.
* **Eight positive rows to seven, same height:** exactly 15 input diagrams fail to keep two positive rows within this range. Their heights are 48,61,80,86,127,140,206,207,219,285,298,506,1028,1041,1168. These are retention failures of specified inputs, not failures of seven-term existence. The replay prints the exact diagrams.
* **Five tetrahedral rows:** using T_i=i(i+1)(i+2)/6 with zero padding, the exact port sweep finds a coherent path from **2 through 125000** retaining two positive rows at every step, no resets. It reports 2124 reachable positive-pair keys at the last height. This certifies a stronger move condition than the [older one-row path](../pollock_ferrers_local_moves_20261203/SHELLS.md) but a much shorter range. The packed scan processes 21,168,765 diagrams including height 0 and 1. Packed words are safe integers and equal rows are handled as distinct occurrences.

## 3. Why a five-term scale selector cannot copy the seven-term method verbatim

In centered tetrahedral coordinates use Θ(u)=(u³−u)/6, so Θ(2v)=(4v³−v)/3. The latter is a permutation modulo T=2^k: it permutes mod 2 and its derivative (12v²−1)/3 is odd, giving a unique bit at every lift. This gives an exact singleton report, analogous to the bijectivity of O used in the [movable prime scales](../pollock_movable_dyadic_prime_20261204/README.md). But two symmetric pairs give a **binary** quadratic residual:
```
Θ(aT+x)+Θ(aT−x)+Θ(bT+y)+Θ(bT−y)+Θ(2v)
 = 2Θ(aT)+2Θ(bT)+Θ(2v)+T(a*x²+b*y²).
```
The pair baseline is a multiple of T.

**Fixed-bank obstruction.** Fix any finite collection of coefficient pairs (a,b) of positive integers, a bound 2v≤C₀T, and finitely many allowed scale offsets T_i=2^{j_i}T, j_i nonnegative fixed. The bank cannot cover every target in a positive-width cubic shell [A T³,B T³], 0<A<B, for every sufficiently large dyadic T. In fact in any one fixed class N=r_T mod T_max, at least a fixed positive proportion of the candidate indices t with N=r_T+tT_max miss all these selectors, as T grows. Positivity constraints on offsets can only enlarge the misses.

Proof. In that class each scale has one possible v mod T_i, hence uniformly at most K=ceil(C₀/2)+1 singleton indices. For each stencil/scale/singleton slot choose a distinct odd prime p not dividing 2ab, with (−ab/p)=−1. These can be chosen independent of T and the actual singleton values, by the nontrivial quadratic character and primes in its reduced residue classes. The normalized residual for the slot is affine in t, with slope T_max/T_i a power of two. Prescribe its value p mod p². This prescription solves uniquely for t mod p². But a*x²+b*y² divisible by an inert p forces both x and y divisible by p, contradicting its exact valuation one. The CRT across the slots produces an arithmetic progression of t uniformly avoiding the bank, with modulus at most the product of the fixed p². Each shell has order T² candidates in the chosen class, so the progression meets it for all sufficiently large T. It does not matter how many offsets x,y were searched. Nothing here excludes moving the centers beyond the fixed bank, unbounded singleton-phase counts, odd-centered singleton branches, or a different five-row geometry.

Example: a=b=1, singleton 0<2v≤2T, and N≡0 mod T give exactly 2v=2T. Every N≡4Θ(T)+Θ(2T)+3T mod 9T is a miss for that stencil (use p=3). The comparable octahedral pair identity has coefficient 4aT, and [Brady's seven-term method](https://arxiv.org/abs/1509.04316) uses three pairs and a singleton instead. The binary inert-prime obstruction exposes why deleting one pair and keeping finitely many cached choices does not implement the five-term conjecture.

## Replay

Each JavaScript block is independent. The first emits both lists of blocked diagrams, the second verifies the reset count, and the third runs the packed 125000 tetrahedral certificate.
```js

const O=i=>(2*i*i*i+i)/3,T=i=>i*(i+1)*(i+2)/6;
function den(f,N){let S=[];for(let i=0;f(i)<=N;i++)S.push(f(i));return S;}
function sums(f,k,N){let rows=den(f,N),old=new Uint8Array(N+1);old[0]=1;for(let t=0;t<k;t++){let cur=new Uint8Array(N+1);for(let a of rows)for(let x=0;x<=N-a;x++)cur[x+a]|=old[x];old=cur;}return old;}
function blocked(k,d){
 const C=11579,N=Math.floor(k*(C-d)/(k-2)), good=sums(O,5,C), holes=[];for(let h=0;h<=C;h++)if(!good[h])holes.push(h);
 const rows=den(O,N).slice(1),cand=Array.from({length:N+1},()=>new Set());
 for(let a of rows)for(let b of rows)if(a<=b)for(let h of holes){let n=a+b+h-d;if(n<=N&&a+(k-1)*b<=n)cand[n].add(a);}
 let out=[];
 for(let n=0;n<=N;n++)for(let a of cand[n]){
  let R=rows.filter(b=>b>=a && n+d-a-b>=0 && n+d-a-b<=C && !good[n+d-a-b]);
  function dfs(P,j,s){if(P.length===k){if(!s)out.push([n,P]);return;}
   for(let i=j;i<R.length;i++){let b=R[i];if((k-P.length)*b>s)break;
    if(P.every(u=>n+d-u-b>=0&&n+d-u-b<=C&&!good[n+d-u-b]))dfs([...P,b],i,s-b);
   }
  }
  dfs([a],0,n-a);
 }
 return {counts:out.length,N,heights:new Set(out.map(x=>x[0])).size,max:out.at(-1),short:out.slice(0,20),out};
}

console.log([blocked(7,1),blocked(8,0)]);
```
```js

const O=i=>(2*i*i*i+i)/3,T=i=>i*(i+1)*(i+2)/6;
function den(f,N){let S=[];for(let i=0;f(i)<=N;i++)S.push(f(i));return S;}
function sums(f,k,N){let rows=den(f,N),old=new Uint8Array(N+1);old[0]=1;for(let t=0;t<k;t++){let cur=new Uint8Array(N+1);for(let a of rows)for(let x=0;x<=N-a;x++)cur[x+a]|=old[x];old=cur;}return old;}

function run(f,k,N,mode){
 const rows=den(f,N),layers=Array.from({length:N+1},()=>[]);
 function go(P,r,s){if(P.length===k){layers[s].push(P);return;}
 for(let i=r;i<rows.length&&s+(k-P.length)*rows[i]<=N;i++)go([...P,rows[i]],i,s+rows[i]);}
 go([],0,0);
 const ports=P=>{let C=[];for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)if(P[j]>0&&(mode===1||P[i]>0))C.push(P[i]*N+P[j]);return [...new Set(C)];};
 let V=new Map(),b={cost:0,resets:[]},sections=[],pr=-1,lastH=0;
 for(let n=2;n<=N;n++){
  let best={cost:Infinity},W=new Map();
  for(let P of layers[n]){const K=ports(P);let O={cost:n===2?0:b.cost+1,resets:n===2?[]:[...b.resets,n]};
   for(let i of K)if(V.has(i)&&V.get(i).cost<O.cost)O=V.get(i);
   for(let i of K)if(!W.has(i)||W.get(i).cost>O.cost)W.set(i,O);
   if(O.cost<best.cost)best=O;}
  if(!Number.isFinite(best.cost))throw Error(n);
  if(best.cost!==b.cost)sections.push([n,best.cost, W.size]);
  b=best;V=W;
 }
 return {best:b,sections,terminal:V.size,N};
}

console.log(run(O,7,506,0));
```
```js

const O=i=>(2*i*i*i+i)/3,T=i=>i*(i+1)*(i+2)/6;
function den(f,N){let S=[];for(let i=0;f(i)<=N;i++)S.push(f(i));return S;}
function sums(f,k,N){let rows=den(f,N),old=new Uint8Array(N+1);old[0]=1;for(let t=0;t<k;t++){let cur=new Uint8Array(N+1);for(let a of rows)for(let x=0;x<=N-a;x++)cur[x+a]|=old[x];old=cur;}return old;}

function packedT(N){
 const rows=den(T,N),n=rows.length, B=128, NN=B*B;
 if(n>B)throw Error("wider encoding needed");
 const layers=Array.from({length:N+1},()=>[]);
 let records=0;
 function go(len,lo,s,p){if(len===5){layers[s].push(p);records++;return;}
 for(let i=lo;i<n&&s+(5-len)*rows[i]<=N;i++)go(len+1,i,s+rows[i],B*p+i);}
 go(0,0,0,0);
 let V=new Uint8Array(NN),W=new Uint8Array(NN),terminal=0;
 const A=Array(5).fill(0);
 for(let h=2;h<=N;h++){
  W.fill(0);terminal=0;
  for(let p of layers[h]){let ok=h===2;
   for(let k=4;k>=0;k--){A[k]=p%B;p=(p-A[k])/B;}
   if(!ok)for(let i=0;i<4;i++)if(A[i])for(let j=i+1;j<5;j++)if(V[A[i]*B+A[j]])ok=true;
   if(ok)for(let i=0;i<4;i++)if(A[i])for(let j=i+1;j<5;j++){let l=A[i]*B+A[j];if(!W[l])W[l]=1,terminal++;}
  }
  if(!terminal)return {N,h,records};
  [V,W]=[W,V];layers[h]=null;
 }
 return {N,records,terminal};
}
console.log(packedT(125000));
```
