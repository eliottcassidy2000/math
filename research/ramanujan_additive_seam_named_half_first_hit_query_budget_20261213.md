# Sharp first-informative half-cost query budgets at the second and third seam costs

A query specifies a nonzero **named normal** and obtains the two costs of its opposite affine halves with their side labels. The total-cost level is promised. At the second level the exact deterministic worst-case number of queries needed to see a nongeneric response is **q/8−1**. At the third level it is **q/4−1**. The same numbers lower-bound exact full-mask reconstruction even if the edited row is given at the outset. These are exact first-hit budgets, not claims of exact full-reconstruction query complexity.

## Which answers see the hidden directions?

Let U=K⊥ be the three-dimensional annihilator of the optimal fiber direction, v the edited row and d its covector. Use the [exact two affine-half spectra](https://github.com/eliottcassidy2000/math/blob/ffb31850efd96021680ff8adcdde757e17e677f4/research/ramanujan_additive_seam_second_cost_affine_half_spectrum_20261213.md), subtracting the known half-size minimum.

- At the second level, d is outside U. The generic opposite costs are {0,3q/16}, with the larger cost on the side containing v. The exceptional normals are the nonzero vectors of S=U+span(d), a four-space: a ∈ U gives the elevated four-fiber baseline; a=d gives (0,0); a∈d+U other than d gives {0,q/4}.
- At the third level, d is in U and nonzero. The generic costs are {0,q/4}, again with the larger on the side containing v. Precisely the nonzero normals of S=U, a three-space, give the elevated baseline, one of them without an imbalance.

After fixing v, all generic replies therefore have no dependence on S, U, or d. Every S of the stated dimension is realized by a second- or third-cost mask, respectively. Even when only a single S survives the negative transcript, it allows multiple distinct edits with the same v and unchanged generic replies. The claimed full reconstruction lower bound thus follows from the first-hit lower bound even for algorithms that are happy to infer without an explicit hit.

## Blocking exactly a k-dimensional subspace

A fixed codimension-(k−1) subspace W meets every k-dimensional S nontrivially by the dimension inequality. Query its q/2^(k−1)−1 nonzero normals for the upper bound. Conversely suppose the queries answered generically so far form Q with |Q| smaller than this threshold. Put A=Q∪{0}. Starting at span T={0}, grow a subspace disjoint from Q: for dim(T)=j<k choose x outside A+T. This is possible since |A+T|≤2^j|A|≤2^(k−1)|A|<q. Because 0∈A, x is outside T, and x+T avoids Q. Repeating gives a k-space on which the algorithm received no hit. With v fixed an adaptive strategy has a single generic path, so the same proof applies to adaptive deterministic queries. This is the binary point-blocking case of [Bose–Burton’s finite geometry theorem](https://www.sciencedirect.com/science/article/pii/S0021980066800078); the greedy proof here needs only the extremal size, not the equality classification.

A uniformly random order gives expected first-hit budget q/16 at level two and q/8 at level three, because the first hit among 2^k−1 marked positions in a uniformly random ordering of q−1 positions has expectation q/2^k. Those expectations are guarantees for that randomized policy, not minimax lower bounds.

## A reconstruction bound in the same oracle

The hitting subspace W also gives a linear-size reconstruction method. Read all its nonzero normals to obtain T=W∩S, dim(T)=t≥1. Membership in S is constant on every coset of T. The image of S/T in the quotient by W has dimension k−t, and each member of that image has exactly one coset of T as its preimage in S. A nonzero quotient class can thus be checked using at most |W|/2^t queries. When t=1 the quotient image is the whole quotient, so scan only k−1 basis classes. When t≥2 scan at most all 2^(k−1)−1 nonzero classes. This gives worst-case budgets at most 11q/32+O(r) at level two and q/2+O(r) at level three, r=log₂q: after S is known, read up to fifteen normals to get d and U, and obtain the side bits of v on a spanning set of at most r+1 normals avoiding d. The decoder keeps the named normals and sides, not just the anonymous histogram.

The earlier [marked-tiling coset law](https://github.com/eliottcassidy2000/math/blob/08b987ef9b06730826a7913ff78a52a1207381cc/01-canon/theorems/THM-452-doubling-tiling-coset-law.md) distinguishes the enclosing affine fiber from a chosen representative. Here the rare read really is an entire punctured linear space, so hitting it is a projective blocking problem, not a statement about reflection of a tiling.

## Small extremal replay

The replay lists all relevant hidden subspaces and checks every set of one fewer queries at three small orders. The extremal blocking property is about subspaces; it can be checked independently of the large-size seam cost classification.

```js

function dim(n,k){
 const q=1<<n, seen=new Set();
 function go(S){
  if(S.length===1<<k){let mask=0;for(const a of S)if(a)mask|=1<<(a-1);seen.add(mask);return;}
  const inS=new Set(S);for(let a=1;a<q;a++)if(!inS.has(a))go([...S,...S.map(b=>a^b)]);
 }
 go([0]);return [...seen];
}
function verify(n,k){
 const q=1<<n, S=dim(n,k), bound=(q>>(k-1))-1, fixed=(1<<bound)-1;
 if(S.some(m=>!(m&fixed)))throw Error('fixed subspace failed');
 function go(i,b,m){
  if(!b){if(!S.some(v=>!(v&m)))throw Error('blocked too early');return 1;}
  let z=0;for(let j=i;j<=q-b;j++)z+=go(j+1,b-1,m|(1<<(j-1)));return z;
 }
 return [n,k,bound,S.length,go(1,bound-1,0)];
}
console.log([[4,3],[4,4],[5,4]].map(([n,k])=>verify(n,k)));

```
