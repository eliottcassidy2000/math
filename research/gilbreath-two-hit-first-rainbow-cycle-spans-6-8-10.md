# First longer rainbow cycles of half-span guards

The [mod-three split](https://github.com/eliottcassidy2000/math/blob/b359adf6547fcd965f46b17c36a2b999371576e4/research/gilbreath-two-hit-wheel-split-sharp-rainbow-cycle-span.md) and [repeated-color branching](https://github.com/eliottcassidy2000/math/blob/cb977496f93619d5654fe15b69d90f1d28acda27/research/gilbreath-two-hit-small-wheel-k22-collapses-to-matching.md) separate two distinct obstructions. Repeated colors may matter even when there is no cycle. Conversely a cycle with every guard label distinct has a much larger minimum span.

| Rainbow cycle length | Least odd-slot span H | Cyclic vertex word surviving wheel 3,5,7,11 |
|---:|---:|---|
| 4 | 59 | 0,47,6,59 |
| 6 | 89 | 0,71,12,59,6,89 |
| 8 | 137 | 0,83,12,125,18,107,6,137 |
| 10 | 197 | 0,107,6,185,36,167,54,191,24,197 |

These spans are sharp both with wheel 3 alone and with wheel 3,5,7,11. In fact the listed words are admissible for every larger odd-prime wheel avoiding the chosen guard labels: for any additional prime greater than 11 there are at most ten marked slots. This is a geometric test with no prescribed prime slots; particular tapes may impose additional vetoes. It does not complete the fold-40 replay.

## Why the calculation is small

A cycle alternates midpoint shores; after the mod-3 split all its left slots agree mod 3 and all its right slots agree in the other surviving class. Since all edge lengths are odd, all slots on each shore also have the same parity. Thus all prime labels are in one class modulo 6, either 1 or 5. And walking around the cycle gives equal sums of its alternating guard labels. This yields a fast palette-only lower certification even before checking vertices.

Trial division through 197 shows that six and eight primes in one mod-6 palette of (H/2,H] first become available at H=89 and 137 respectively. Up to H=190 there is no ten-prime palette. Between 191 and 196 there are only the following qualifying palettes (with repetitions across spans):
```
101,107,113,131,137,149,167,173,179,191    total 1448
97,103,109,127,139,151,157,163,181,193     total 1420
```
An alternating sum would need five odd primes on each side, but half either total is even. Thus neither palette can make a rainbow ten-cycle. The four-cycle lower bound has the separate two-shore-gap proof in the linked note.

For any candidate, translate its smallest left vertex to zero. The translated cycle stays in [0,H], and every edge of length >H/2 still crosses the midpoint. Therefore all left vertices are 0 mod 6 and right vertices are in a single nonzero prime class mod 6. The following dependency-free enumeration confirms the stated minima and gives the finite witness rule. An exact wheel compatibility check simply asks that the occupied slots miss at least one residue at each wheel prime.

```js
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true};
function cycle(H,K,wheel){
 const P=new Set(Array.from({length:H},(_,i)=>i+1).filter(q=>2*q>H&&q>3&&prime(q)));
 for(const r of [1,5]){
  if([...P].filter(q=>q%6===r).length<K)continue;
  const right=Array.from({length:H+1},(_,i)=>i).filter(x=>2*x>H&&x%6===r);
  const left=Array.from({length:H+1},(_,i)=>i).filter(x=>2*x<=H&&x%6===0);
  const adj=new Map([...left,...right].map(i=>[i,(2*i<=H?right:left).filter(j=>P.has(Math.abs(j-i)))]));
  function dfs(path,used){
   const v=path.at(-1);
   if(path.length===K) return adj.get(v).includes(0)&&!used.has(v)&&wheel.every(p=>new Set(path.map(x=>x%p)).size<p)?path.slice():null;
   for(const b of adj.get(v)){
    if(path.includes(b)||used.has(Math.abs(b-v)))continue;
    path.push(b);const q=Math.abs(b-v);used.add(q);
    const ans=dfs(path,used);
    if(ans)return ans;
    path.pop();used.delete(q);
   }
  }
  const ans=dfs([0],new Set());
  if(ans)return {H,ans,palette:ans.map((x,i)=>Math.abs(x-ans[(i+1)%ans.length]))};
 }
}
function first(N,wheel,B=230){
 for(let H=N;H<=B;H++){const z=cycle(H,N,wheel);if(z)return z;}
}
for(const N of [4,6,8,10]) console.log(N,first(N,[3]),first(N,[3,5,7,11]));
```

Three earlier techniques suggest the test: [four-vertex rooted comparisons](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) explain the cycle closure constraint, [prime-ending flows](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) suggest separating directional palettes before summing, and the [affine phase transport in the Collatz chart](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) suggests retaining the actual vertex word, not merely the alternating equality of edge labels.
