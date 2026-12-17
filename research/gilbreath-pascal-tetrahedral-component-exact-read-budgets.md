# Sharp physical read budgets in a marked Pascal tetrahedron

In the [nearest-component theorem](https://github.com/eliottcassidy2000/math/blob/d932bcd7282ab7a3d79a069d5da99752f8ce3102/research/ramanujan-gilbreath-pascal-nearest-components-survive-intact.md), fix the component label B. Hidden shapes are edges e of K_B. A coefficient at T⊆B is zero iff e⊆T, and otherwise has known sign. Outputs test only whether the hidden edge equals one specified edge, because their restrictions to B are supported at the empty mask and the hidden edge. The upper cancellation read is common.

For |B|=4 there are ten nonconstant coefficient reads: six pair-equality probes and four vertex nonincidence probes (the triples). Three triple reads identify the edge, since its fourth incidence follows by total degree two; two binary reads cannot distinguish six choices. Four triples give distance two, hence correct a flagged erasure; three bits with distance two allow at most four words by pairing along one fixed coordinate. One wrong bit requires eight fixed reads, or six adaptive reads. Output-only noiseless recovery requires five equality probes, even adaptively, since all no answers must leave at most one possibility. If only one representative of each informative output test is available, its full bank has distance two and cannot correct an error; physical replicas are a different model.

For distance three, omitting two vertex probes would leave the edges from a common third vertex to those two omitted vertices at distance at most two. With exactly one omitted vertex, every singleton edge probe is forced: compare two edges sharing one endpoint, of which just one contains the omitted vertex. With all vertex probes present, adjacent hidden edges already differ twice, disjoint edges four times. The omitted singleton probes must and may form a matching. This proves the eight-read optimum on the tetrahedron, with exactly three banks. More generally it gives b+binom(b,2)−floor(b/2) for b≥4 if only pairs and co-singletons are available; other subset sizes could improve larger b.

The exact one-lie adaptive replay tracks candidate masks A (no lie used) and B (lie used), and never repeats an address:
```js
const E=[3,5,6,9,10,12], T=[3,5,6,9,10,12,7,11,13,14];
const masks=T.map(t=>E.reduce((s,e,i)=>s|((t&e)===e?1<<i:0),0));
const mem=new Map();
function f(a,b,R){
  let z=a|b;if((z&(z-1))===0)return 0;
  let key=a+64*b+4096*R;
  if(mem.has(key))return mem.get(key);
  let best=100;
  for(let i=0;i<10;i++)if((R>>i)&1){
    let m=masks[i], q=R^(1<<i);
    let u=f(a&m,(b&m)|(a&~m),q),v=f(a&~m,(b&~m)|(a&m),q);
    best=Math.min(best,1+Math.max(u,v));
  }
  mem.set(key,best);return best;
}
if(f(63,0,1023)!==6)throw Error("wrong budget");
```
An empty state is harmless, since no consistent hidden edge yields it. The recurrence gives both the lower bound and a decision tree via its minimizing choices. These statements hold over every field after reducing reported coefficients to known-sign-versus-zero bits; they do not find B, nor assert a prime realization.

Three archive cues: the [aligned Pascal census](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-aligned-optimizer-binomial-census.md) separates the size of the carrier from identifying a point; the [Petersen critical deletion mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-critical-deletion-tetrahedron-code.md) points to opposite edge pairs as meaningful omissions; and the [marked Plücker chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-tetrahedral-plucker-frieze-mc3-returns.md) suggests retaining the known sign rather than charging it as a separate unknown.
