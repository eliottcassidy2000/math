# The second quartic weight at every fixed small edit radius k≥7

2026-12-12. [Littlewood's fixed-sparsity quartic profile](https://github.com/eliottcassidy2000/math/blob/30ac52c8e487d22714b9f8b582cfc43fc1d5872d/05-knowledge/results/littlewood_tournament_quartic_arc_sparsity_exact_profile_20261212.md) finds the least number of changed four-cycle signs at switching/reversal edit radius k. There is also an exact **next** weight at each fixed radius k≥7 with n≥2k+1:
```
least:       k(n−3)(n−k−1),           a k-edge star;
next:        k(n−3)(n−k−1)+2(k−3)(n−1),
             a (k−1)-edge star plus an edge joining two of its leaves.
```
These are fixed-edit-radius statements, not the next two weights over the full quartic code. At the next value the described flip support is necessary in a minimum-size gauge (and any such support attains it).

## Count disjoint pairs before counting individual cycles

For a k-edge flip support F, let J be its number of disjoint edge pairs, P the number of unoriented three-edge paths (not necessarily induced), and C the number of four-cycles in F. Parity inclusion-exclusion on each four-cycle in the full host gives the exact excess over the star value:
```
2(n−5) J + 4 P − 8 C.
```
The formula uses n−3 host cycles through an adjacent edge pair, two through a disjoint pair, one through a three-edge path, and none through any other three-edge shape. Each C contributes four distinct paths in F, and a given path has at most one closing edge. Hence P≥4C, so the last two terms are nonnegative.

Let d be the maximum degree of F. If 4≤d≤k−2, choose a vertex of degree d. Every one of the k−d edges off its star misses at least d−2 of the star edges, so J≥(k−d)(d−2)≥2(k−4), by concavity in d on [4,k−2]. If d≤3 then the number of adjacent pairs is at most 2k by the degree sum, so J≥k(k−5)/2≥2(k−4) for k≥7. Thus in either case the excess is at least 4(n−5)(k−4), strictly greater than 2(k−3)(n−1): after cancelling factors this uses (k−5)n>9k−37, which holds for n≥2k+1 and k≥7.

Only d=k−1 can supply the runner-up. The extra edge touches either two, one or zero of the star leaves. The three pairs (J,P) are respectively (k−3,2(k−3)), (k−2,k−2), (k−1,0), with C=0. The excesses are respectively 2(n−1)(k−3), 2(n−3)(k−2), and 2(n−5)(k−1). The first is strictly the smallest when n≥2k+1. Degree k gives only the star, proving the result.

Finally a k-edge support at n≥2k+1 really has minimum gauge size k. Any nonempty cut contains at least n−1≥2k edges, and any complement of a cut contains at least n(n−2)/4≥2k. Symmetric difference with such a set cannot make the k-edge support smaller. Conversely a minimum-size gauge can always be used to represent any pair at radius k. This checks that the fixed-size support proof applies to the intended quotient metric.

## Replay

The code verifies the three extremal shape counts and checks randomly generated supports deterministically at both n=2k+1 and n=3k+2, for 7≤k≤24. Its path counter chooses the central edge and counts valid endpoints; each cycle is counted four times in its closing-edge tally. The proof above establishes the exact extremum without random sampling. Run in Node; success is silent.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
function stats(n,F){
 const N=Array.from({length:n},()=>new Set());
 for(const [i,j]of F){N[i].add(j);N[j].add(i);}
 const d=N.map(z=>z.size),A=d.reduce((s,v)=>s+v*(v-1)/2,0),k=F.length;
 let p=0,c4=0;
 for(const [u,v] of F)for(const x of N[u])if(x!==v)for(const y of N[v])if(y!==u&&x!==y){p++;if(N[x].has(y))c4++;}
 ok(c4%4===0,"cycle accounting");
 const D=k*(k-1)/2-A;
 return {D,p,c:c4/4,m:Math.max(...d),ex:2*(n-5)*D+4*p-2*c4};
}
let sd=31;const rng=()=>((sd=(Math.imul(sd,1664525)+1013904223)>>>0)/2**32);
for(let k=7;k<=24;k++)for(const n of [2*k+1,3*k+2]){
 const base=Array.from({length:k},(_,i)=>[0,i+1]);
 const triangle=[...base.slice(0,-1),[1,2]];
 const branch=[...base.slice(0,-1),[1,k]];
 const far=[...base.slice(0,-1),[k,k+1]];
 const goal=2*(n-1)*(k-3);
 ok(stats(n,base).ex===0,"star");
 ok(stats(n,triangle).ex===goal,"triangle-star");
 ok(stats(n,branch).ex===2*(n-3)*(k-2)&&stats(n,branch).ex>goal,"branch");
 ok(stats(n,far).ex===2*(n-5)*(k-1)&&stats(n,far).ex>goal,"far");
 const P=Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
 for(let t=0;t<160;t++){
  const S=new Set();while(S.size<k)S.add((rng()*P.length)|0);
  const a=stats(n,[...S].map(i=>P[i]));
  if(a.m<=k-2)ok(a.D>=2*(k-4)&&a.ex>goal,"lower tier");
 }
}
```
