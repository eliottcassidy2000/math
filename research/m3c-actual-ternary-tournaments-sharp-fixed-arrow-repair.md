# Sharp fixed-arrow repair for the actual ternary M3c tournament aliases

The [exact-score ternary classification](https://github.com/eliottcassidy2000/math/blob/451ebdc57e6c608f39483f0f4f6e96969d2b312d/research/heraclitus_runner_m3c_ternary_fibers_cyclic_modules_exact_census.md) leaves just one kind of ambiguity on actual tournaments: a cyclic reversal of three equal shores. This gives a much smaller universal read bank than [repair of arbitrary weighted edge charts](https://github.com/eliottcassidy2000/math/blob/e74b194d7a0d45b3cce4ead0c8c89a4d5d2b7609/research/m3c-modular-blind-spot-exact-edge-repair-cuts.md). The baseline observations here are **all exact integer vertex scores and all labelled triangle curls modulo 3**. The supplementary bank consists of distinct named arrows, fixed before the tournament or its baseline observations are given.

If 3 does not divide n, the baseline already distinguishes all tournaments. Now write n=3m. For any balanced split into three m-vertex sets, there is an edge chart whose only alias reverses exactly the arrows between the three shores: choose arbitrary tournaments within the shores and direct all between-shore edges cyclically. This is strongly connected, and reversing the cycle preserves the baseline. Conversely, by the classification these are all the possible pairs.

## Exact distance of a fixed bank

For a graph H of read edges, the distance is exactly the least number of H-edges crossing among three parts of size m. The balancing condition is essential: deleting any collection of reads can create an ambiguity only if the residual connected components fit without splitting in three m-vertex bins. A graph partition with no crossing reads is genuinely bad because it can be used as the three shores of a cyclic tournament, not merely as a weighted model.

For t wrong arrow reads and e missing reads, set q=2t+e. When **0≤q≤2m−1**, the sharp number of supplementary arrows is

    m + 2t + e.

It is achieved by reading a star with m+q spokes: the center's shore contains at most m−1 of its leaves, so at least q+1 spokes cross every balanced split. It has distance exactly q+1 because one can place m−1 leaves beside the center. The allowed range is precisely when the star fits inside n vertices.

For the lower bound, delete up to q reads from any bank of fewer than m+q arrows, leaving at most m−1 arrows. This residual graph always admits a balanced three-way partition with no crossing reads, by the packing lemma below. The original bank therefore had distance at most q, and cannot correct t errors and e erasures: erase up to e differing positions and split the remaining discrepancies between the two candidate reports. This also covers budgets bigger than the number of reads. The formula is for the stated range; denser regimes are not asserted.

## The packing lemma and minimum clean/one-erasure banks

If a graph on 3m vertices has at most m edges and every component has size at most m, greedily place every non-singleton component wholly inside any of three bins of capacity m, then fill with singletons. Suppose a component of size s≤m first fails. Each bin already holds at least m−s+1 vertices from non-singleton components, so their spanning trees require at least half that many edges in each bin. Together with the failing component's s−1 edges this forces at least

    (3/2)(m−s+1)+s−1 = m+(m−s+1)/2 > m

edges, a contradiction. Any graph of at most m−1 edges automatically has component sizes at most m. With exactly m edges, the only way to avoid the packing is one tree on m+1 vertices, with all other vertices isolated. This classifies every optimal clean bank, not just the star.

With one erasure and m≥2, an optimal bank has m+1 edges and every single-edge deletion must leave a tree on m+1 vertices. If the bank is acyclic, an edge-containing component other than the main one would survive some deletion together with a second edge component, so the bank itself is a tree on m+2 vertices. Every deletion must detach just a singleton: this forces a star. If it has a cycle, all its edges must lie on that one cycle, since a deletion must destroy all cycles. Hence the only optimal one-erasure banks are a star on m+2 vertices or a cycle on m+1, plus isolated vertices. Both attain the bound. For m=1 the size-two star is the only type.

This is a universal bank selected in advance. After reading the baseline, an unresolved fiber has two specified candidates; a single targeted noiseless arrow between two of the detected shores then suffices. Keeping scores only modulo 3 instead of exact integers would bring back component rotations and unbalanced shores, so the sharp budget here is not valid in that weaker model.

## Finite replay at six vertices

~~~js
const n=6,m=2,E=[];
for(let i=0;i<n;i++)for(let j=0;j<i;j++)E.push([i,j]);
const masks=[];
for(let c=0;c<3**n;c++){
 let x=c,A=[],k=[0,0,0];for(let i=0;i<n;i++){A.push(x%3);k[x%3]++;x=Math.floor(x/3);}
 if(k.every(v=>v===m))masks.push(E.reduce((z,[i,j],l)=>z+((A[i]!==A[j]?1:0)<<l),0));
}
function pc(u){let n=0;while(u){n++;u&=u-1;}return n;}
const best=Array(4).fill(Infinity);
for(let H=0;H<1<<E.length;H++){
 const d=Math.min(...masks.map(C=>pc(C&H)));for(let j=0;j<4;j++)if(d>j)best[j]=Math.min(best[j],pc(H));
}
if(best.join()!=="2,3,4,5")throw Error(best);
~~~
