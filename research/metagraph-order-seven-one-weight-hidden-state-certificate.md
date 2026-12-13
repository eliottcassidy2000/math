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
