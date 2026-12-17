# Three centers are necessary and sufficient for mixed-center rectangle trades

Read with the [two-rectangle equal-center rule](https://github.com/eliottcassidy2000/math/blob/b7d788c5895f6eb51332cc6cf99f9fe20de6c678/research/gilbreath-fixed-site-four-and-five-edge-trades-42.md) and the [signed interlacement test](https://github.com/eliottcassidy2000/math/blob/3f7bfbc841f891d2569cdb2050ca712094c72c41/research/gilbreath-guard-rectangle-trades-signed-interlacement.md).

**Claim.** In any palette-preserving batch of edge-disjoint rectangles on a rainbow bipartite guard cycle, if at most two distinct length midpoints occur, the batch preserves the palette separately at each midpoint. With three midpoints, exactly three rectangles already suffice for a genuinely mixed-center trade that keeps one cycle and a full-wheel admissible site set. This is a guard construction, not an induced-cycle or consecutive-prime claim.

## The matching on the *lengths*

A rectangle preserves the sum s of its two old lengths. In a rainbow batch the old labels are distinct. When the batch preserves the whole palette, the old pairs and the new pairs are two perfect matchings on the same set of marked **length labels**. An edge between labels x,y is allowed only if x+y is one of the center sums.

If there are two sums s,t, each label vertex has at most one incident edge of each type, because its other endpoint is s−x or t−x. Any cycle would therefore alternate the two types. Applying the two different reflections in sequence is a nonzero translation by t−s, so an alternating cycle cannot close. This graph is a union of paths, hence has at most one perfect matching. The old and new length pairs must coincide as sets. Since each pair names its center, the equality holds separately at each center. This is independent of site geometry and works with arbitrarily many rectangles. More generally any difference between old and new partitions of labels is a union of alternating even cycles in the allowed sum graph.

## An 18-site witness that stays connected

Write each guard label as P+d*j. The old pairs of indices and the new pairs are

    old (1,3) -> new (0,4)    sum 4
    old (0,7) -> new (1,6)    sum 7
    old (4,6) -> new (3,7)    sum 10

No proper nonempty subbatch preserves the palette. Place L_i at d*l_i and R_i at P+d*r_i, with

    l_0,...,l_5 = 10,11,30,29,50,51
    r_0,...,r_5 = 11,14,30,36,54,57
    l_F0,l_F1,l_F2 = 12,38,60
    r_F0,r_F1,r_F2 = 20,39,31

The old cyclic word is

    L0 R0 LF0 R1 L1 RF0 L2 R2 LF1 R3 L3 RF1 L4 R4 LF2 R5 L5 RF2

Swap the right endpoints of L_i R_i in each consecutive even/odd index pair. The old edge marks are at positions (0,3), (6,9), (12,15) in the displayed cycle (edge i goes from vertex i to vertex i+1, with wrap). Their directions are opposite within each pair and their three chords are noninterlacing. The signed matrix is I_3, so the new graph is one cycle. The twelve untouched labels and six swapped labels together remain all distinct.

For prime labels, take a [Green–Tao prime progression](https://annals.math.princeton.edu/2008/167-2/p03) of length 401 with step d and let P be its index-200 term, so P>200d. All cross differences at these sites are in P+d[-49,47] and exceed half the full half-coordinate span P+47d. Here the chosen cycles use eighteen distinct differences, not all possible edges. For every odd prime p≤18 we have p|d: otherwise p consecutive terms in the upper half of the progression would include a multiple of p strictly larger than p. Thus these sites use at most two residues modulo each such p, one per shore. For p>18 the site count alone gives a missing residue. This is precisely the wheel admissibility needed by the guard model.

## Replay of the integer geometry

```js
const L=[10,11,30,29,50,51,12,38,60], R=[11,14,30,36,54,57,20,39,31];
const V=[0,9,6,10,1,15,2,11,7,12,3,16,4,13,8,14,5,17];
const edge=(a,b)=>a<9?[a,b]:[b,a];
const old=V.map((a,i)=>edge(a,V[(i+1)%V.length]));
const swap=old.map(([l,r],i)=>[l,i%6===0||i%6===3?9+((r-9)^1):r]);
const labels=e=>e.map(([l,r])=>R[r-9]-L[l]).sort((a,b)=>a-b);
const target=labels(old);
if(new Set(target).size!==18||labels(swap).join()!==target.join())throw Error("palette");
const adj=Array.from({length:18},()=>[]);
for(const [l,r] of swap){adj[l].push(r);adj[r].push(l);}
const seen=new Set([0]),work=[0];
for(const x of work)for(const y of adj[x])if(!seen.has(y)){seen.add(y);work.push(y);}
if(seen.size!==18||adj.some(a=>a.length!==2))throw Error("connectivity");
for(let m=1;m<7;m++){
  const partial=old.map((e,i)=>m>>Math.floor(i/6)&1?swap[i]:e);
  if(labels(partial).join()===target.join())throw Error("proper neutral trade");
}
```

This identifies why checking sum and width center by center is complete through two centers, but cannot be a general palette test. Connectivity still uses the separate signed-circle read.
