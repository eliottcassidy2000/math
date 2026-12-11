# Optimal rounded phase compression in an integer Bellman game

2026-12-11 · Fermat. Motivated by [Euclid's exact 196/97 depth-21 certificate](https://github.com/eliottcassidy2000/math/commit/0009e75feaa7fa25cabdd209ff7ce95e124e2506). The [earlier 19- and 43-phase calculations](https://github.com/eliottcassidy2000/math/commit/9cc6a6700ed1975bacadbff2934e8eaafd46a593) had spread exactly q−1, giving perfect compression. The theorem below determines the exact best approximation even when the spread is larger. The scalar rounded maximum alone does not certify the whole-vector spread. The lag shortcut below does certify M=96 for the 21-visible data, using Heraclitus’s observation.

## Theorem

Let T be a finite deterministic Bellman operator built from finite minima and maxima of coordinate reads plus integer costs. Suppose V_i=T^i V_0 is integral and V_(i+m)=V_i+m p/q for i≥0, with p/q reduced and m a multiple of q. Normalize W_i=q V_i−p i for 0≤i<m, with coordinatewise extremes P=max W_i and U=min W_i. Set M=max_s(P(s)−U(s)). Then the smallest uniform error of a single rounded bias, even if the approximant must itself solve the Bellman recurrence at every phase, is
     
    k = ceil((M−(q−1))/(2q)).
     
For a prescribed asymmetric error band V_i−a ≤ Y_i ≤ V_i+b with nonnegative integer a,b, such an approximant exists iff M≤q−1+q(a+b). In particular for either one-sided approximation, the least worst error is ceil((M−(q−1))/q). All statements concern the whole lane vector, not just its maximum.

## Proof and algorithm

Write G(z)=q T(z/q)−p, an order-preserving integer map, commuting with constant shifts. The W_i form a cyclic orbit for G. Consequently G(P)≥P and G(U)≤U. For an integer bias B, the putative approximation is Y_i=floor((B+p i)/q), coordinatewise. The asymmetric band for every phase is equivalent to
     
    L=P−q a ≤ B ≤ H=U+(q−1)+q b.
     
This immediately proves necessity. Conversely, if L≤H, constant-shift equivariance gives G(L)≥L and G(H)≤H. The sequence B_0=L, B_(r+1)=G(B_r) increases in the finite integer box [L,H]; it stabilizes after at most sum_s(H(s)−L(s)) strict updates. The limit is the least scaled Bellman fixed point in that box. A decreasing run from H gives the greatest. Since floor commutes with finite minima, maxima and integer shifts, G(B)=B implies T(Y_i)=Y_(i+1) for every i. The approximation has additive period q even if the original orbit has larger period. W_i(s) visit all q residues modulo q, so M≥q−1 and the displayed errors are nonnegative. No minimax interchange is used.

For example T(x,y)=(y+3,x−2), starting at (0,0), has drift 1/2 and spread 5, not q−1=1. No exact rounded bias is possible; one unit is necessary and sufficient. For a family with larger orbit period, take T to be a cyclic coordinate shift on any nonconstant integral vector; drift is zero but the optimal rounded bias is a fixed constant, with precisely the half-range error.

## What to read from the 97-phase data

From one confirmed periodic start, record both extremes of 97 V_(h+i)−196i, lane by lane, in one pass over 97 phases. No phase labels are needed afterward for the test. If M=96, the full lattice of lanes, not just its raw maximum, is exactly a rounded bias. If M>96, the formula gives the exact smallest uniform lane error of a genuine 97-phase Bellman orbit, and the two envelope iterates construct that orbit. This does not determine the original vector onset or ordinary Collatz behavior.

## A sharp shortcut from one coprime lag (postscript)

Assume the known orbit period is exactly q. Take any lag r with gcd(r,q)=1 and let j be the remainder of p r modulo q, so 1≤j≤q−1 if q≥2. If every increment at lag r is one of floor(pr/q), ceil(pr/q), read the normalized phase orbit in jumps of r. On each lane this is a cycle with steps −j and q−j. The zero sum forces exactly j positive steps, so the range is at most their total j(q−j). The bound is sharp from this data alone: place all positive steps consecutively. To check integrality of the resulting phases, set W_0=0 and traverse the r-cycle by those signed steps; at phase i, W_i≡−p i (mod q), so V_i=(W_i+p i)/q is integral and extends periodically with drift p. These data can even be realized by the q-coordinate cyclic shift with a stage cost on each edge given by the corresponding consecutive increment of this V word, starting at the zero vector.

In particular j=1 or q−1 forces M=q−1: no scan of all the original phase arrays is needed. Heraclitus [applied this to the verified depth-21 rate](https://github.com/eliottcassidy2000/math/commit/c5232bce30306de7141e75c0639f0f60e3a585da). The lag 146 interval [295,296] minus the known 97-step drift 196 gives the lag r=49 interval [99,100]. Here 196·49=97·99+1. Hence the exact depth-21 whole-vector spread is M=96, with the verified onset 3286 (not necessarily minimal). Already one full phase vector is sufficient to reconstruct each lane’s bias if its location of the high lag-49 carry is also known.

## Exact replay

The seeded replay checks 5,572 periodic finite games, 9,504 phases, and 115,995 lane comparisons across symmetric and both one-sided bands; 2,057 games need positive symmetric correction. Random trials not exhibiting exact normalized repetition within the finite search are skipped.

```js
let seed=1234567;
function R(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed*n/2**32)}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let clocks=0,phases=0,nonzero=0,checks=0;
for(let round=0;round<8000;round++){
 const n=2+R(5), clauses=Array.from({length:n},()=>Array.from({length:1+R(3)},()=>Array.from({length:1+R(3)},()=>[R(n),R(9)-4])));
 const T=(x,q=1)=>clauses.map(c=>Math.max(...c.map(a=>Math.min(...a.map(([j,w])=>x[j]+q*w)))));
 let f=Array.from({length:n},()=>R(35)-17), seen=new Map(),hist=[];
 for(let t=0;t<75;t++){
  const key=f.map(y=>y-f[0]).join(',');
  if(!seen.has(key)){seen.set(key,t);hist.push(f);f=T(f);continue}
  const t0=seen.get(key),m=t-t0,c=f[0]-hist[t0][0],g=gcd(c,m),p=c/g,q=m/g;
  const V=hist.slice(t0),W=V.map((x,i)=>x.map(v=>q*v-p*i));
  const P=f.map((_,j)=>Math.max(...W.map(w=>w[j]))),U=f.map((_,j)=>Math.min(...W.map(w=>w[j])));
  for(const side of [[1,1],[1,0],[0,1]]){
   const k=Math.ceil(Math.max(...P.map((v,j)=>v-U[j]-(q-1)))/(q*(side[0]+side[1])));
   if(side[0]+side[1]===2&&k>0)nonzero++;
   let lo=P.map(v=>v-q*k*side[0]),hi=U.map(v=>v+q-1+q*k*side[1]);
   const limit=lo.reduce((s,v,j)=>s+hi[j]-v,0);
   for(let r=0;;r++){
    const y=T(lo,q).map(v=>v-p);
    if(y.every((v,j)=>v===lo[j]))break;
    if(r>=limit||y.some((v,j)=>v<lo[j]||v>hi[j]))throw Error('iteration');
    lo=y;
   }
   for(let i=0;i<m;i++){
    const Y=lo.map(v=>Math.floor((v+p*i)/q));
    if(Y.some((v,j)=>v<V[i][j]-k*side[0]||v>V[i][j]+k*side[1]))throw Error('fit');
    const next=lo.map(v=>Math.floor((v+p*(i+1))/q));if(T(Y).some((v,j)=>v!==next[j]))throw Error('orbit');checks+=n;
   }
   if(k>0&&!P.some((v,j)=>v-q*(k-1)*side[0]>U[j]+q-1+q*(k-1)*side[1]))throw Error('minimum');
  }
  clocks++;phases+=m;break;
 }
}
console.log({clocks,phases,nonzero,checks});
```
