# Gilbreath cones: exact balanced endpoint cost when the deficit is one

For a row of n+1 integers in [0,M], repeatedly take neighboring absolute differences. Let d_L,d_R be the distances of its two endpoints to {0,M}. If the apex is M−1, the exact maximum of min(d_L,d_R) for every integer M≥1849 is:

| Depth n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Exact maximum | 0 | 0 | 1 | 1 | 1 | 1 | 2 | 3 | 4 | 4 | 4 | 5 | 8 |
| Reflected marked histories | 2 | 6 | 18 | 46 | 124 | 322 | 908 | 2712 | 10312 | 50848 | 342896 | 3125106 | 37348008 |

The last row counts histories with the first larger parent on the left, not distinct base rows modulo reflection. For a direct depth-13 witness at every M in range, use

```
[M−40,16,M−5,1,M,0,M,0,M,0,0,1,3,8].
```

The endpoints cost 40 and 8, and its apex is M−1.

## Why a single cap suffices

1. For each cell, keep following a larger parent toward the base to mark one path. Reversing a marked child of value w forces the two adjacent parents to be w+l and l, in one of the two placements, with 0≤l≤M−w. Since w≥M−1, either the unit is released at one sibling or it reaches the marked base cell. There are no fractional losses to mix.
2. On either side of these two parents the next value must solve |x−a|=b, with a already placed and b given by the old row. The only possibilities are a+b and a−b in [0,M]; take coincident choices only once. Thus the replay is exhaustive and admits only genuine cones, not lower or upper ledger envelopes. Reflection fixes the first direction because the objective is invariant under reflection.
3. By the [sharp named-site cap theorem](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md) every cell through depth 13 has distance at most B=binom(12,6)=924 from its nearest cap. For M>2B the cap bit b and signed error e in x=bM+e are unique. At two parents with the same bit, the child is |e−e'| and has bit 0: the alternative, a value ≥M−B, is impossible because errors of equal bits have equal weak sign and their difference is ≤B. At opposite bits the child is M−(|e|+|e'|). A bit-0 child in this case would require the three deviations of the comparison to sum to M. At row k (distance k below the apex), let B_k=binom(k−1,floor((k−1)/2)) for k≥1. Use the named-site bound on the two adjacent parents: for k≥3 at most one is an endpoint, so their joint deviation is at most B_k+B_(k−1), and the child adds at most B_(k−1). A uniform safe threshold is therefore **M> B_13+2B_12 = 1848**, since B_12=462, and the expression increases with k. The first two rows trivially have sum at most 3. No universality is asserted for smaller caps.

Consequently opposite bits must produce bit 1, and the rule is exactly independent of M above the stated threshold. Conversely scaling the bit part of an actual cone from one such M to another keeps all cells in [0,M], all error magnitudes, and the absolute-difference equations. The transfer is a bijection.

## Exact replay (JavaScript)

```js
const replay = (M,N)=>{
const V=Array.from({length:N+1},(_,i)=>new Int32Array(i+1)); V[0][0]=M-1;
const best=Array(N+1).fill(-1), wit=[], count=Array(N+1).fill(0);
function grow(k,p){
const old=V[k-1], v=V[k];
for(let t=0;t<(k===1?1:2);++t){const m=p+t,s=p+1-t,d=M-old[p];
for(let l=0;l<=d;++l){v[m]=old[p]+l;v[s]=l;left(p-1);}
function left(j){
 if(j<0){right(p+2);return;}
 const a=v[j+1],b=old[j];
 if(a+b<=M){v[j]=a+b;left(j-1);}
 if(b>0 && a>=b){v[j]=a-b;left(j-1);}
}
function right(j){
 if(j>k){
 count[k]++;
 const h=Math.min(v[0], M-v[0],v[k], M-v[k]);
 if(h>best[k]){best[k]=h;wit[k]=Array.from(v);}
 if(k<N)grow(k+1,m);return;
 }
 const a=v[j-1],b=old[j-1];
 if(a+b<=M){v[j]=a+b;right(j+1);}
 if(b>0 && a>=b){v[j]=a-b;right(j+1);}
}
}
}
grow(1,0);return {best,wit,count};}
const {best,count,wit}=replay(4000,13);
if (best.slice(1).join() !== "0,0,1,1,1,1,2,3,4,4,4,5,8") throw Error("maxima");
if (count.at(-1)!==37348008) throw Error("count");
for (let n=1;n<=13;n++) for (const M of [1849,4000,104729]){
  let a=wit[n].map(x=>x>2000?M+x-4000:x);
  while(a.length>1) a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
  if(a[0]!==M-1) throw Error("witness");
}
```

The [two-sided loss ledger](https://github.com/eliottcassidy2000/math/blob/f75903a9f0dd502d29c94b5e3cd5ec22a5d37c31/research/gilbreath-two-sided-loss-ledgers-depth-thirteen.md) allows real losses and gives an upper bound for a different optimization. The [weighted endpoint frontier](https://github.com/eliottcassidy2000/math/blob/01da581c70cacfc06c6468790ca95c1b13800bcf/research/euler-gilbreath-shared-endpoint-weighted-frontier.md) isolates mixed budgets; here the shared loss is discrete and the two endpoints must be realized by the same cone. The [rooted observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) has the same distinction between a named comparison and its projection. This result treats synthetic integer cones, not prime adjacency or the prime-2 wall.
