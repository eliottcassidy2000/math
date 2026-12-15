# Two anchored Gilbreath addresses leave a signed-balance register

This closes the endpoint question left by the [free-endpoint wheel decoder](https://github.com/eliottcassidy2000/math/blob/80ddf9c5f5b2ab2f7c37d74268a387db36a646e6/research/gilbreath_wheel_preserving_physical_gap_edit_distance_20261215.md). It is complementary to the [minimum-displacement decoder](https://github.com/eliottcassidy2000/math/blob/90831743476e1e0afdf4ad9aee1b31474c05ae1d/research/gilbreath_rigid_odd_wheel_physical_parity_edits_20261215.md): here the original half-gap cap is retained, both endpoints are fixed, and the target parity word can vary over the complete Gilbreath code.

## Exact balance
Write p'_i=p_i+2W z_i, W odd, z_0=z_n=0, and half-gaps g'_i=g_i+W d_i with d_i=z_(i+1)−z_i. Suppose 1≤g_i≤B≤2W. Then d_i can only be −1, 0 or +1. An odd step is possible upwards at g_i≤B−W and downwards at g_i≥W+1; the two ranges are disjoint. Thus a requested flip has a forced signed charge, if it is possible at all. An unchanged gap has zero charge and zero cost. Both fixed endpoints are equivalent to asking for total charge zero. A word satisfying that constraint lifts by prefix summation without violating order, cap or named wheel residues.

## Weighted periodic decoder with a Laurent register
Use the [linear-time parity-code recursion](https://github.com/eliottcassidy2000/math/blob/ea960503c6abcbe97c8e6e72241b44207fd868fd/research/ramanujan_gilbreath_linear_time_parity_run_distance_20261215.md) on the half-gap word, after removing the forced term c binom(j,d) modulo 2 in the order-d target. Pool repeated addresses. Each address has a pair of charge-indexed tables, one per candidate bit: the table entry at its only possible charge is its number of flips, or the table is empty when a gap is frozen. Replace addition of costs in the usual split recursion by min-plus convolution across charges, and replace the minimum across alternatives by pointwise minimum. Equality at the split yields pairs (a+c,b+d); the free-first-half split yields (min(a+c,b+d),min(a+d,b+c)), now with these table operations. In the full free base case choose the pointwise minimum site by site, then convolve across sites; in the zero-code base case just convolve the zero-bit tables. This is exact because paired groups always contain disjoint original observations. The final table at charge zero gives minimum total half-gap change after multiplication by W; backtracking gives a witness. Keeping ordinary generating polynomials rather than min-plus tables counts repairs by charge and cost.

For n gaps, d<n and the least period ceiling P, this uses O(n²+P) operations in the rigid B≤2W regime. Each pair of original observations contributes to the convolution product bound at most once in the fixed merge tree, while initializing and handling the linear-width arrays costs O(n log P+P). For general B, use all admissible integer steps of the requested parity in each starting table. The same proof gives a pseudo-polynomial bound quadratic in the available total drift range up to a constant and linear setup; no fixed intermediate displacement envelope is claimed.

## Replay
At d=26, use the first 20,000 consecutive odd-prime starts with 64 labels (63 gaps) and each window's own max half-gap B. The capped rigid cases are:

| W | Windows with B≤2W | Free-end feasible (0,1) | Both endpoints pinned (0,1) |
|---:|---:|---:|---:|
| 15 | 18,992 | 5,993, 6,007 | 0, 0 |
| 35 | 20,000 | 25, 25 | 0, 0 |
| 105 | 20,000 | 0, 0 | 0, 0 |

Thus the physical span mark alone kills all previously feasible W=35 repairs in this sample. It is not enforced by optimal Hamming distance or even by the capped free-endpoint norm. Verified the exact full finite charge table on 5,000 small cases by exhaustive codeword enumeration. This concerns relaxed ordered edits, not the existence of consecutive-prime replacements or an infinite run bound for actual primes.

```javascript
function combine(A,B){const O=new Map();for(const [a,x] of A)for(const [b,y] of B){const z=a+b,c=x+y;if(c<(O.get(z)??Infinity))O.set(z,c);}return O;}
function merge(A,B){const O=new Map(A);for(const [a,x] of B)if(x<(O.get(a)??Infinity))O.set(a,x);return O;}
function finish(C,m){if(!m||m===C.length){let y=new Map([[0,0]]);for(const [a,b] of C)y=combine(y,m?merge(a,b):a);return y;}const q=C.length/2,D=[];for(let j=0;j<q;j++){const [a,b]=C[j],[c,d]=C[j+q];D.push(m<=q?[combine(a,c),combine(b,d)]:[merge(combine(a,c),combine(b,d)),merge(combine(a,d),combine(b,c))]);}return finish(D,m<=q?m:m-q);}
function balances(g,W,B,d,c){let P=1;while(P<=d)P*=2;const C=Array.from({length:P},()=>[0,0]),Q=Array.from({length:P},()=>[0,0]),F=Array.from({length:P},()=>[false,false]);for(let j=0;j<g.length;j++){const e=((g[j]&1)^(c&&((j&d)===d)?1:0))^1,s=g[j]+W<=B?1:(g[j]-W>=1?-1:0),i=j%P;if(!s)F[i][e]=true;else{C[i][e]++;Q[i][e]+=s;}}
return finish(C.map((cs,i)=>cs.map((k,b)=>F[i][b]?new Map():new Map([[Q[i][b],k]]))),d);}
let seed=19,checks=0;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>10)%n};for(let t=0;t<5000;t++){const W=1+2*rnd(6),B=1+rnd(2*W),n=2+rnd(13),d=rnd(Math.min(n,7)),c=rnd(2),g=Array.from({length:n},()=>1+rnd(B)),Z=new Map();for(let A=0;A<1<<d;A++){let fee=0,z=0,ok=true;for(let i=0;i<n;i++){let bit=c*((i&d)===d);for(let j=0;j<d;j++)if((i&j)===j)bit^=(A>>j)&1;if(bit===(g[i]&1))continue;let s=g[i]+W<=B?1:(g[i]-W>=1?-1:0);if(!s){ok=false;break;}z+=s;fee++;}if(ok&&fee<(Z.get(z)??Infinity))Z.set(z,fee);}const t2=balances(g,W,B,d,c);if(Z.size!==t2.size||[...Z].some(([z,f])=>t2.get(z)!==f))throw Error('mismatch');checks++;}
const primes=[],N=300000,S=new Uint8Array(N+1);for(let p=2;p<=N;p++)if(!S[p]){if(p>2)primes.push(p);for(let j=p*p;j<=N;j+=p)S[j]=1;}const gaps=primes.slice(1).map((v,i)=>(v-primes[i])/2);let out={};for(const W of [15,35,105]){let best=[Infinity,Infinity], eligible=0, free=[0,0], pinned=[0,0],starts=[null,null];for(let i=0;i<20000;i++){const g=gaps.slice(i,i+63),B=Math.max(...g);if(B>2*W)continue;eligible++;for(let c=0;c<2;c++){const z=balances(g,W,B,26,c);if(z.size)free[c]++;const h=z.get(0)??Infinity;if(h<Infinity)pinned[c]++;if(h<best[c]){best[c]=h;starts[c]=primes[i];}}}out[W]={eligible,free,pinned,best,starts}}console.log({out,checks});
```
