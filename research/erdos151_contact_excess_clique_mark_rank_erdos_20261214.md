# Erdős #151: contact excess localizes the higher clique marks

**Local necessary screens, not a new order threshold.** In the untouched degree-nine order-43 charts left by the contact ledger, the bicircular graph test can normally retain all but at most **one** outsider, not discard every outsider of support size greater than two. At order 42, the analogous low-excess regime pins any four-way mark to a tetrahedral boundary over two disjoint link edges.

The input is the [bicircular clique-mark screen](https://github.com/eliottcassidy2000/math/blob/e2a0f517d1cd55bcefbc90a59eb1cacae97d8b66/research/fermat_erdos151_bicircular_support_and_clique_conflicts_20261214.md) and the [order-43 contact screen](https://github.com/eliottcassidy2000/each-problem/blob/11e5f2e89600196c216ab740b380e24746de152b/erdos-151/untouched-center-contact-supply-order-43.md). The order-43 case has since been [closed by separate exchanges](https://github.com/eliottcassidy2000/math/blob/33f62ac8f18cb2bac51f69e31c59399a135b3660/research/erdos151_untouched_center_order43_doubled_and_transversal_20261214.md); the new rank bound also applies to the order-42 search.

## Mark rank is paid for by the contact excess

Let S be the open neighborhood of the center, let P(x) be all the parents in S of outsider x, and let w outsiders have one contact. In a counterexample there are no zero-contact outsiders; each one-contact outsider is a simple mate. Define E=L−2u+w, where L is the contact supply and u the exterior size. Then the number of high outsiders (at least three contacts) is at most E, and their joint excess over two is at most E.

Mark inclusion-minimal subfamilies of an exterior clique whose supports have empty intersection. In a mark of size r, choose a parent p_i in the intersection of all supports except support i. This parent must be missing from support i; the p_i are pairwise distinct. Thus support i contains at least r−1 distinct parents. A mark of size r≥4 consumes at least r(r−3) units of contact excess. Moreover, for r≥3 all incidences to the chosen p_i are nonfree: each p_i is adjacent to at least two vertices of the exterior clique and closes a triangle with them. A size-two mark remains an adjacent pair with disjoint supports.

When the link is triangle-free, each size-three mark uses at least one high outsider. Indeed, any two-contact outsider in a minimal triple uses two distinct witness parents, and both contacts are nonfree. These parents must form a link edge, or S plus that outsider is safe. Nor can such a two-contact ordinary outsider touch a simple parent: the ordinary outsider and that parent's mate would replace the parent. In particular an all-two-contact mark would require a triangle in the link. On the five-edge link P3 plus three K2's there is only one pair of adjacent link edges, so a triple with a single high outsider must use the unique two ordinary representatives of those adjacent edges.

## The order-43 graph reduction

Here u=33, L≤62, and the old residue has w in {4,5,6}. Thus E≤w−4≤2, there are at most two high outsiders, and no mark of size four or greater. If there is at most one high outsider, all triple marks share it (in fact there is at most one triple mark). If there are two, then w=6 and there are exactly three nonsimple parents. All triple marks still share a vertex:
- With no one-high triple, every triple contains both high outsiders.
- With precisely one one-high triple, its high outsider is also in every two-high triple.
- If both high outsiders make a one-high triple, these use the same ordinary representatives over the edges ab,bc of the link path. Both high supports contain a,c and omit b. A two-high triple would need an ordinary pair with one parent in each high support's difference from the other. Its two parents must be nonsimple, hence in {a,b,c}; no such pair exists. The two triples already share an ordinary representative.

In particular at most three triple marks occur, and deleting at most one chosen outsider removes them all. On the remaining family F (at least 32 outsiders) let the pair graph join adjacent vertices with disjoint parent sets. Every independent Y in this graph has a common parent for each of its cliques: otherwise a minimal mark of size at least three would remain. If Y is dependent in the transversal matroid of its parent sets, Hall gives some Y' with |Y'|>|union of its parent sets|, and replacing those parents is safe. The matroid is now transversal, **not necessarily bicircular**, because F can retain a high outsider. Thus the hypothetical pair graph must have vertex-cover number at least |F|−rank(F)≥23; with no high outsider the bound is 24. A cover of size 22 or a three-coloring suffices to reject a chart. This recovers one unit beyond the earlier exact-two screen, while making the conflicts an ordinary graph.

## Order 42: the tetrahedral boundary is not arbitrary

With the same five-edge link, u=32 and L≤62. When w≤6, E≤4. A mark of size four therefore requires E=4 and exactly four high outsiders, each with exactly three contacts: the four complements of singletons on four witness parents. On these four parents every three-subset must contain a link edge, because those four representatives have entirely nonfree contacts and an independent three-parent support would allow a single-vertex extension. In P3 plus three K2's, the induced link on the four witness parents must consequently be a matching of size two. Indeed, if it has at most one edge or has two adjacent edges, it contains an independent triple; no other graph on four sites can occur as an induced subgraph of this link. In particular there is at most one potential four-way mark, on the full set of four high outsiders. No mark of rank at least five can occur.

The [bicircular atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/37059f8e416b0234901db6d037895452c10c5b9f/concepts/marked-link-extension/bicircular-rank-and-clique-marks.md) retains the clique witnesses along with the parent matching. This revision uses the contact excess to bound the dimension of that witness before any enumeration. The independent [exact-face swap](https://github.com/eliottcassidy2000/each-problem/blob/a6df24d0d8b569eebd2ce8a96231365849e3bc81/erdos-151/order-42-all-outsiders-triple-marks.md) subsequently excludes even these four-way marks at an untouched order-42 center. The present contribution is the geometric classification of potential witnesses and the sharper single-deletion pair-only localization with at most two high outsiders.

## Exact structural replay

The triple loop overapproximates actual adjacency: it accepts any pairwise-intersecting support triple with empty total intersection, after routing every low member to a nonsimple link edge. All 299,880 choices of nonsimple parents and two exact-three supports have a common hit for their triple marks, with at most three marks. On the fixed labeled link, exactly nine four-parent witness sets pass the every-triple-has-an-edge test.

```js

const link=[[0,1],[1,2],[3,4],[5,6],[7,8]].map(([a,b])=>(1<<a)|(1<<b));
const bits=n=>{let k=0;while(n){n&=n-1;k++;}return k;};
const sets=k=>Array.from({length:512},(_,i)=>i).filter(i=>bits(i)===k);
let marks=0,cases=0;
for(const X of sets(3)){
 const low=link.filter(e=>(X&e)===e),T=sets(3);
 for(let i=0;i<T.length;i++)for(let j=i;j<T.length;j++){
  const Q=[...low,T[i],T[j]];let n=0, spine=(1<<Q.length)-1;
  for(let a=0;a<Q.length;a++)for(let b=a+1;b<Q.length;b++)for(let c=b+1;c<Q.length;c++){
    if(!(Q[a]&Q[b])||!(Q[a]&Q[c])||!(Q[b]&Q[c])||(Q[a]&Q[b]&Q[c]))continue;
    n++;spine&=(1<<a)|(1<<b)|(1<<c);
  }
  if(n&&!spine)throw Error('no common hit');
  marks=Math.max(marks,n);cases++;
 }
}
let fours=0;
for(const Q of sets(4)){
 const edges=link.filter(e=>(e&Q)===e);
 const covers=sets(3).filter(t=>(t&Q)===t).every(t=>edges.some(e=>(e&t)===e));
 const matching=edges.length===2&&(edges[0]&edges[1])===0;
 if(covers!==matching)throw Error('four-set');
 if(covers)fours++;
}
if(cases!==299880||marks!==3||fours!==9)throw Error({cases,marks,fours});

```
