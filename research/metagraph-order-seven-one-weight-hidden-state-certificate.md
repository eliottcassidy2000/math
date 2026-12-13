# Order seven requires 1,024 hidden states, even for one weighted statistic

**Atlas-first path.** The [rooted size-change card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) calls for retaining the fiber rather than only its size. The [end-overlap card](https://github.com/eliottcassidy2000/abstract-structures/blob/b4ffbd29dc6cfe4c89a2a0ba328e8a66a76e3318/abstract-concepts/tiling-overlap-fibonacci-memory-and-arithmetic-charts.md) links a full-word Hankel-rank proof for orders five and six. Here a single weighted read of the class process suffices for the next order. This is a finite order-seven statement, not a universal theorem in the window length.

## One scalar sequence instead of all observation words

Fix a directed consecutive spine and independently orient all chords in the rolling window. Let T_c(i,j) count order-seven tilings in ordinary unrooted class c from labeled six-site prefix i to labeled six-site suffix j. The six-site chart has ten free chords, hence q=1,024 states. Each row and column of the sum over c has total b=32, so the stationary state distribution is uniform.

Assign each of the 456 classes a positive integer weight w_c according to the deterministic enumeration and seed below, and set M=Σ_c w_c T_c. Define m_k as the expected product of the observed weights over k consecutive windows. Then
```
m_k = 1ᵀ M^k 1 / (q b^k).
```
The q-by-q Hankel array with entry q b^(i+j) m_(i+j), for 0≤i,j<q, is the product of the row matrix (1ᵀ M^i)_i and the column matrix (M^j 1)_j. The deterministic replay gives full rank to both over the prime field of size 65,521, so the array has rank q over the rationals. Normalizing rows and columns by the powers of b and q does not change the rational rank.

For any stochastic hidden-state model using s states that exactly reproduces the observed process, the same weighting yields an s-by-s transfer matrix. Its scalar moment Hankel rank is at most s. In fact even an unconstrained linear time-invariant model that reproduces only this scalar sequence needs dimension at least q: the weighted product statistic alone certifies the lower bound. Thus **1,024 is exact**, since the original overlap model attains it. This is not a claim that the 456 classes are themselves hidden states, that one short one-step histogram contains this information, or that noisy and finite-precision estimation is equally hard.

## Why the replay is exact

Orient the six spine edges forward in every seven-site chart, enumerate all 32,768 settings of the other chords, and canonically classify by the least adjacency word among labelings sorted by score, permitting every permutation inside equal-score cells. The score restriction does not remove any isomorphism because scores are invariants. Record the two overlapping suffix masks. To avoid constructing a matrix indexed by exponentially many observation words, work directly with the two cyclic-vector tests for M and its transpose. The 1,024 rows in each test introduce a new pivot, modulo the prime, at each step. The seed only chooses one certificate; no probability estimate is used.

Three atlas analogies specify what this test does and does not measure. [Compactness and an exit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/compactness-vs-construction/README.md) separates having finitely many latent states from accessing or using them efficiently. [Exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) draws the boundary between this nonzero minor and robustness to empirical errors. [Coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) motivates testing all powers of one coherent transfer, instead of separately optimizing a one-step summary. None substitutes for the exact rank check.

## Replay

```js

const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:Math.max(n-i-2,0)},(_,j)=>[i,i+2+j])).flat();
const score=x=>{let u=0;while(x){x&=x-1;u++}return u};
function edges(n) {
 const e=pairs(n), f=pairs(n-1), C=new Map();let A,canon,P=[];
 function order(r){
  if(P.length===n){let z=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)z=2*z+(A[P[i]]>>P[j]&1);canon=Math.min(canon,z);return;}
  for(let j=0;j<n;j++)if(r>>j&1){let allowed=true;for(let k=0;k<n;k++)if((r>>k&1)&&d[k]<d[j]){allowed=false;break;}if(allowed){P.push(j);order(r^1<<j);P.pop()}}
 }
 let d;
 for(let m=0;m<1<<e.length;m++){
  A=Array(n).fill(0);for(let i=0;i<n-1;i++)A[i]=1<<(i+1);
  e.forEach(([i,j],k)=>{if(m>>k&1)A[i]|=1<<j;else A[j]|=1<<i});
  d=A.map(score);canon=Infinity;order((1<<n)-1);
  let l=0,r=0;
  f.forEach(([i,j],k)=>{l|=(A[i]>>j&1)<<k;r|=(A[i+1]>>(j+1)&1)<<k});
  if(!C.has(canon))C.set(canon,[]);C.get(canon).push([l,r]);
 }
 return [1<<f.length,[...C.values()]];
}
const n=7,[q,F]=edges(n),P0=65521, seed0=426523473;
let seed=seed0;
const rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
const inv=new Int32Array(P0);inv[1]=1;
for(let i=2;i<P0;i++)inv[i]=(P0-Math.floor(P0/i)*inv[P0%i]%P0)%P0;
function trial(){
 const w=F.map(()=>1+rng()%(P0-1)), a=[],b=[],c=[];
 F.forEach((es,i)=>{for(const [l,r] of es){a.push(l);b.push(r);c.push(w[i]);}});
 function rank(trans){
  const from=trans?b:a,to=trans?a:b,global=Array(q);
  let v=new Int32Array(q).fill(1);
  for(let t=0;t<q;t++){
   let z=v.slice(),found=false;
   for(let j=0;j<q;j++)if(z[j]){
    let p=global[j];
    if(!p){let u=inv[z[j]];for(let k=j;k<q;k++)z[k]=z[k]*u%P0;global[j]=z;found=true;break;}
    let u=P0-z[j];for(let k=j;k<q;k++)z[k]=(z[k]+p[k]*u)%P0;
   }
   if(!found)return t;
   let W=new Float64Array(q);
   for(let j=0;j<c.length;j++) W[from[j]]+=c[j]*v[to[j]];
   v=Int32Array.from(W,x=>x%P0);
  }
  return q;
 }
 return [rank(false),rank(true)];
}
const out=trial();if(q!==1024||F.length!==456||out.some(x=>x!==q))throw Error('rank certificate');console.log({n,q,g:F.length,out});

```

## Independent short-word certificate

There are **236** distinct next-class histograms among the 1,024 marked suffixes. Nevertheless the past and future word spans are both full by length four: modulo 2 the cumulative ranks at lengths 0 through 4 are **1, 194, 656, 912, 1024** in each direction. Therefore joint probabilities of words of length at most eight already give a full-rank witness (clear the row and column powers of 32 before reducing modulo 2). The smaller ranks at lengths below four are stated only over F₂; we do not infer a rational lower bound on the needed word length from them.

This second replay does not use the first one's class canonizer. Once it encounters a chart from a new isomorphism class, it generates that class's entire fiber by enumerating the representative's Hamilton spines and re-encoding their chords. Its word elimination processes only a basis at each depth, because applying any class matrix to a dependency preserves that dependency. Packing coordinates as binary words makes this replay short and deterministic.

```js

const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:Math.max(n-i-2,0)},(_,k)=>[i,i+2+k])).flat();
function bank(n){
 const E=pairs(n),S=pairs(n-1), t=1<<E.length,owner=new Int32Array(t).fill(-1),C=[];
 for(let m=0;m<t;m++)if(owner[m]<0){
  const A=Array(n).fill(0),path=[];
  for(let i=0;i<n-1;i++)A[i]|=1<<(i+1);
  E.forEach(([i,j],k)=>{if(m>>k&1)A[i]|=1<<j;else A[j]|=1<<i});
  const cur=C.length;C.push([]);
  function visit(L,used){
   if(path.length===n){let k=0;E.forEach(([i,j],h)=>{k|=(A[path[i]]>>path[j]&1)<<h});if(owner[k]>=0&&owner[k]!==cur)throw Error('two owners');owner[k]=cur;return;}
   let next=(L<0?(1<<n)-1:A[L])&~used;
   for(;next;next&=next-1){let bit=next&-next,j=31-Math.clz32(bit);path.push(j);visit(j,used|bit);path.pop();}
  }
  visit(-1,0);if(owner[m]!==cur)throw Error('self not found');
 }
 for(let m=0;m<t;m++){
  let l=0,r=0;
  S.forEach(([i,j],h)=>{l|=(m>>E.findIndex(e=>e[0]===i&&e[1]===j)&1)<<h; r|=(m>>E.findIndex(e=>e[0]===i+1&&e[1]===j+1)&1)<<h});
  C[owner[m]].push([l,r]);
 }
 return [1<<S.length,C];
}
function depths(q,C,rev){
 const v0=new Uint32Array(q/32).fill(0xffffffff),basis=Array(q);let count=0;
 function add(v){
  const w=v.slice();
  for(let b=0;b<w.length;b++)while(w[b]){
   let j=32*b+31-Math.clz32(w[b]&-w[b]),p=basis[j];
   if(!p){basis[j]=w;count++;return true;}
   for(let i=b;i<w.length;i++)w[i]^=p[i];
  }
  return false;
 }
 let front=[v0],A=[1];add(v0);
 while(front.length&&count<q){
  const next=[];
  outer:for(const u of front)for(const es of C){
   const v=new Uint32Array(q/32);
   for(const pair of es){
    const a=pair[rev],b=pair[rev^1];
    v[a>>5]^=((u[b>>5]>>>(b&31))&1)<<(a&31);
   }
   if(add(v)){next.push(v);if(count===q)break outer;}
  }
  front=next;A.push(count);
 }
 return A;
}
const n=7,[q,C]=bank(n);
const M=Array.from({length:q},()=>[]);
C.forEach((es,i)=>{const c=new Map();for(const [a,b] of es)c.set(a,(c.get(a)||0)+1);for(const [a,x] of c)M[a].push(i+':'+x);});
const profiles=new Set(M.map(x=>x.join())).size,A=[depths(q,C,0),depths(q,C,1)];
if(profiles!==236||A.some(r=>r.join()!=='1,194,656,912,1024'))throw Error('word-span replay');
console.log({q,classes:C.length,profiles,A});

```
