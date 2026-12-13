# A203069: exact local packing through eight double-miss centers

A double miss is a pair of consecutive primes whose primality is never queried by the greedy permutation, not a pair absent from the output. Use the [exact prime-core and collar criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb). Except for the prefix center 47, the center p is 47 mod 210, all p+B are prime for B={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}, and p−36, p−34 are composite. The unread pair is (p+6,p+12).

The [third-pair search](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce) and [fourth-pair search](https://github.com/eliottcassidy2000/math/commit/543ab9c57ea63aa0c87669cf22af9dc825bf72e5) concern actual primes. Independently of those numerical gaps, here are sharp *locally admissible* packing distances. Euclid independently obtained the rows through five, the pairwise counterexample, and conditional tightness in [the concurrent atlas note](https://github.com/eliottcassidy2000/abstract-structures/blob/2188722b2ce4e6154dc7e66b0eeece5998236826/matrix-tournament/a203069-double-miss-cluster-packing.md). The new rows here are six through eight, and the conditional realization below specifies the intervening non-events as well.

| Centers | Minimum diameter | All minimum center offsets, divided by 210 |
|---:|---:|:---|
| 2 | 420 | 0,2 |
| 3 | 2,730 | 0,2,13 or 0,8,13 |
| 4 | 10,500 | 0,31,44,50 |
| 5 | 17,430 | 0,31,44,50,83 |
| 6 | 32,340 | 0,31,44,50,83,154 |
| 7 | 64,050 | 0,19,112,253,255,286,305 |
| 8 | 77,910 | 0,46,85,195,288,319,338,371 |

## Common-residue test

For an integer offset set S containing 0, the core C is the union of B+210s over s in S. For each prime q let R_q(s) be the set of anchor residues a such that none of a+210s+B vanish modulo q. The exact criterion for admissibility is that the intersection of R_q(s) over the whole S is nonempty at every q≤11|S|. Larger primes have more residue classes than the total core cardinality. In particular we must retain a set of admissible anchor residues, not merely a count or the pairwise compatibility graph. For example, {0,2,8} is pairwise admissible but fails jointly modulo 13 and 17. At 13 the anchor allowed set is {8,9,12}, and requiring the offsets 0 and 2 leaves only 8. Adding offset 8 then demands 8+16 ≡11 mod 13, which is not allowed.

The replay keeps each intersection as an exact integer bitset, chooses offset indices in increasing order, and discards a branch only when a mask becomes empty or too few compatible indices remain. It checks the entire smaller span and every witness at the displayed span, not just the first survivor. For the implication to actual prime cores, any non-prefix center is at least 257, so every core-site prime exceeds 88. The replay separately checks all possible second centers within 77,910 of the prefix center 47 for the requisite core, and finds none.

## Conditional realization, with no extra events in the window

More generally let S be any nonempty admissible finite normalized set, and let I be any fixed finite integer interval containing S. Require every position in S to be a double-miss center and every other position in I not to be one. Form the core C as above. To force the positive events' collars composite, mark the two offsets 210s−36 and 210s−34 for every s in S. To kill each unwanted candidate t in I minus S, also mark its center offset 210t. None of these marked sites belongs to C: offsets in one 210-cell occupy the disjoint named slots, and the core has width only 42. Remove any duplicates among marks.

Choose one distinct prime per marked site, each exceeding 11|S| and the largest absolute difference between a marked site and a core site. At its assigned prime force the marked site, and no core site, to vanish. Combine those congruences and one surviving anchor residue at each prime at most 11|S| by CRT into a single progression a+Mt. At primes dividing M every desired core form is already nonzero, and at other primes the positive core forms cannot cover all residues, since those primes exceed 11|S|. Thus the forms a+Mt+c (c∈C) are an admissible prime-tuple family. For sufficiently large t, every forced divisible site is composite. Dickson's conjecture would give infinitely many anchors realizing exactly the requested events in I. In particular each minimum pattern in the table would occur infinitely often as a block of consecutive double-miss events. This does not prove the existence of even one tight cluster of actual primes.

The same language gives a simple extension rule in the opposite direction: any admissible pattern S extends to a larger one by adding a sufficiently distant offset divisible by every prime at most 11(|S|+1). At every possibly obstructing prime the new packet then duplicates the anchor packet's residue restrictions. Thus arbitrarily large locally realizable clusters exist, while their exact minimum spacing is a higher-order packing problem.

## Replay (Node.js)

```js
const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12], wrap=(x,p)=>(x%p+p)%p;
const primes=n=>Array.from({length:n-1},(_,j)=>j+2).filter(q=>Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(i=>q%i));
const ps=primes(132);
const R=ps.map(q=>Array.from({length:q},(_,a)=>Array.from({length:q},(_,r)=>r).reduce((mask,r)=>B.every(b=>wrap(r+210*a+b,q)!==0)?mask|(1n<<BigInt(r)):mask,0n)));
function atSpan(k,L){let found=[];const Q=ps.filter(q=>q<=11*k);
const a=Array.from({length:L+1},(_,n)=>Q.map((q,j)=>R[j][n%q]));
function intersect(U,V){const W=[];for(let j=0;j<U.length;j++){const w=U[j]&V[j];if(!w)return null;W.push(w);}return W;}
function rec(S,T,C){if(S.length===k){found.push(S);return;}if(C.length<k-S.length)return;for(let i=0;i<=C.length-(k-S.length);i++){const n=C[i],V=intersect(T,a[n]);if(V)rec([...S,n],V,C.slice(i+1).filter(y=>intersect(V,a[y])));}}
rec([0],a[0],a.slice(1).map((_,i)=>i+1).filter(n=>intersect(a[0],a[n])));return found;
}
function min(k,L){let lo=0,hi=L;const x=atSpan(k,hi);if(!x.length)return [null,[]];while(hi-lo>1){const m=(hi+lo)>>1;if(atSpan(k,m).length)hi=m;else lo=m;}return [hi,atSpan(k,hi)];}


const best=[2,13,50,83,154,305,371];
const words=[[[0,2]],[[0,2,13],[0,8,13]],[[0,31,44,50]],[[0,31,44,50,83]],[[0,31,44,50,83,154]],[[0,19,112,253,255,286,305]],[[0,46,85,195,288,319,338,371]]];
for(let j=0;j<best.length;j++){
  const k=j+2,n=best[j],a=atSpan(k,n);
  if(atSpan(k,n-1).length||JSON.stringify(a)!==JSON.stringify(words[j]))throw Error("span "+k);
  console.log(k,n,210*n,a);
}
if(atSpan(3,8).length || !atSpan(2,6).some(s=>s[1]===6)||!atSpan(2,8).some(s=>s[1]===8))throw Error("pairwise control");
for(let t=1;t<=371;t++){
  const p=47+210*t;
  if(B.every(b=>primes(Math.floor(Math.sqrt(p+b))).every(q=>(p+b)%q)))throw Error("prefix exception");
}
```
