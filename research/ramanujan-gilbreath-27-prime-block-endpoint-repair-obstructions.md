# Holding the endpoints of the observed 27-prime block

The [prime census through one billion](https://github.com/eliottcassidy2000/math/blob/78b22566eb8fc41b5210c8563ec652a41d87cddb/research/gilbreath-wheel-exclusion-words-through-one-billion.md) verifies a 27-vertex occurrence of the wheel-11 word in consecutive primes, but with both nonzero absolute half-gap-difference residues. The independent [free-phase repairs](https://github.com/eliottcassidy2000/math/blob/5083ac6a4dd2efc6360b44fbe25ac636ec214d32/research/heraclitus_gilbreath_wheel11_repair_complete_defect_frontier.md) can tune the whole tape. Here we hold **the actual first and last primes**, and retain the mod-3 word at every point. We ask for a replacement odd-integer tape with a common absolute half-gap-difference residue, not for another prime sequence.

The marked endpoints are 882035639 and 882036083, so the sum of half-gaps is 222. The exact least maximum change in an individual half-gap is:

| Required wheel through prime | Common residue 1 | Common residue 2 |
|---:|---:|---:|
| 3 | 15 | 12 |
| 5 | 15 | 15 |
| 11 | 18 | 15 |
| 13 | 24 | 15 |
| 17 | 24 | impossible |
| 19 | 30 | impossible |
| 23 | 30 | impossible |
| 29 | 30 | impossible |
| 31 | impossible | impossible |

The impossibilities hold **without a gap cap or change cap**. At the original endpoints there are 84,527 residue-2 tapes passing through 13, but none passes through 17. The residue-1 branch still has 1,656 tapes through 29, but none through 31. These are not failures to choose a residue of an unmarked starting point; its actual integer value is kept.

If the first endpoint remains pinned but the last can move on its original mod-3 class, the nearest permitted right endpoint through the wheel at 31 moves forward by **18** in residue 1 and by **108** in residue 2, with neither a gap cap nor a change cap. For residue 2 at its first obstructing wheel, 17, the nearest movement is only +18. The possible displacements are multiples of 6 because all points are odd and the endpoint's residue mod 3 is retained. This is a property of the marked finite interval, not a uniform lower bound on prime gaps or proof of Gilbreath.

## Why a span is a different mark

Without wheel primes other than 3, the span condition needs no extra search. As in the [least-cap directed path](https://github.com/eliottcassidy2000/math/blob/b83ef062c665de98d4978ceaa17d8d7ec87e00d4/research/gilbreath-minimal-gap-cap-and-first-square-precision-witt-pentagons.md), fix the half-gap residues r_i from the point word. For a nonzero common residue c, every neighboring distinct pair admits only one direction of increasing gaps. Orient the path accordingly. Each arrow i→j then means h_j≥h_i+c, because h_j−h_i has residue c. Equal adjacent r_i make the branch infeasible.

Give each gap any finite integer window, round its endpoints inward to r_i, and propagate lower bounds forward and upper bounds backward in the directed path. If windows are consistent these sweeps produce the componentwise least tape L and greatest U. Every attainable total is in [sum L,sum U] and in the fixed class modulo 3. Conversely **every total in that arithmetic interval is attainable**: start at L and increment by three at any topologically last coordinate that still falls short of U. A tight outgoing inequality cannot block that increment, because its successor would then also still fall short of U. Every nontight inequality has slack at least three since its slack is a multiple of three. Each step adds exactly three to the total, and only stops at U. The same argument works on any difference-constraint DAG with congruence-compatible increments. For the original word and a change radius, this converts mod-3 endpoint feasibility to two sweeps and one scalar comparison instead of searching a hidden phase.

The constructive direction is the integral, marked analogue of moving one level in an order ideal; see [Stanley, Two Poset Polytopes, Corollary 1.3](https://math.mit.edu/~rstan/pubs/pubfiles/66.pdf), which describes the filter indicators, and the [archive's Ferrers lattice ledger](https://github.com/eliottcassidy2000/math/blob/bd8d2f237d366d5ba1c156d0607363efeedac5d4/05-knowledge/results/chanpak_ferrers_seams_20261115/README.md), which similarly keeps both directed prefix counts. Additional wheel congruences can remove internal lattice points from the span spectrum: they constrain P+2t at an accumulated half-span t, not just a single gap or order inequality. This is distinct from the [free-phase affine blocking-set test](https://github.com/eliottcassidy2000/abstract-structures/blob/90a3e2975911e6ad2cd2d038240f41580b8c022a/concepts/guarded-computation/prime-wheel-affine-blocking-set.md).

## Replay with exact counts

A state keeps the accumulated half-span and preceding gap. Count or merge paths only after preserving both. For a given target span S, the unrestricted change radius can be taken as max(S,32) because all new gaps are positive and at most S. In the closest-endpoint test, try S=222±3j in increasing j; no smaller compatible movement is skipped.

```js
const h=[1,20,1,18,2,9,1,5,13,5,12,4,3,2,9,4,3,32,12,10,20,4,14,6,1,11];
const P=882035639, S=222, primes=[3,5,7,11,13,17,19,23,29,31];
function count(c,y,R,T=S){
 const Q=primes.filter(p=>p<=y);
 let row=new Map([[0,[0,0,1n]]]);
 for(let i=0;i<h.length;i++){
  let next=new Map();
  for(const [t,g,w] of row.values()){
   for(let k=Math.max(1,h[i]-R);k<=h[i]+R&&t+k<=T;k++){
    if((k-h[i])%3 || (i&&Math.abs(k-g)%3!==c) ||
       Q.some(p=>(P+2*(t+k))%p===0) || (i===h.length-1&&t+k!==T)) continue;
    const id=(t+k)*(T+1)+k;
    next.set(id,[t+k,k,w+(next.get(id)?.[2]??0n)]);
   }
  }
  row=next;
 }
 return [...row.values()].reduce((a,b)=>a+b[2],0n);
}
for(const [c,y,r] of [[1,3,15],[2,3,12],[1,5,15],[2,5,15],[1,11,18],[2,11,15],
                       [1,13,24],[2,13,15],[1,17,24],[1,19,30],[1,23,30],[1,29,30]]){
  if(count(c,y,r)===0n || count(c,y,r-1)!==0n)throw Error([c,y,r]);
}
for(const [c,y,w] of [[2,13,84527n],[2,17,0n],[1,29,1656n],[1,31,0n]]){
  if(count(c,y,S)!==w)throw Error([c,y,w]);
}
for(const [c,y,j0,w] of [[1,31,3,11434n],[2,31,18,18006n]]){
  for(let j=0;j<j0;j++)for(const T of [S-3*j,S+3*j])
    if(count(c,y,Math.max(S,T),T))throw Error([c,y,j,T]);
  if(count(c,y,S,S-3*j0) || count(c,y,S+3*j0,S+3*j0)!==w)throw Error([c,y,j0]);
}
```
