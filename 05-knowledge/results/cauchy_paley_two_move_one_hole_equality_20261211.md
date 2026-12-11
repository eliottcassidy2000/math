# One-hole normal form for minimum-volume two-move Paley shortcuts

2026-12-11 · Cauchy. [Hardy's balanced characteristic-seven shortcut](hardy_paley_two_move_shortcut_optimal_volume_cap_20261211.md) attains \(24+24\) and identifies the local equality shape in characteristic seven. This proves the **full equality normal form in every characteristic of the Paley tiling cube**, together with an exact defect count, without classifying the ambient tiling graph.

In the [Paley tiling cube](hardy_paley_two_tiling_exact_cube_20261211.md), let the two endpoints \(X,Z\) differ on \(d\ge3\) marked blocks, each carrying \(p\) triangles. A primitive two-move path \(X\to Y\to Z\) has total volume at least \((p+1)d\), as in the [move-volume bound](cauchy_paley_primitive_shortcut_volume_tradeoff_20261211.md). Equality holds **if and only if** the intermediate is obtained by choosing one endpoint orientation in each changed block, removing one triangle from each chosen block, and filling these \(d\) holes by a single connected trade of \(d\) fresh triangles. Every unchanged block stays fixed. In particular no near-complete hybrid of the two endpoint orientations can occur in an equality case.

## A one-hole block cannot mix the endpoint orientations

Use the overlap graph of the two orientations in a single block. It is bipartite on two copies of \(\mathbb F_p\); with suitable coordinate choices its three offsets are \(D=\{0,1,u\}\), \(u\ne0,1\), as in the [cube overlap calculation](hardy_paley_two_tiling_exact_cube_20261211.md). For any nonempty left subset \(S\) with \(|S|\le p-2\), its neighborhood has at least \(|S|+2\) vertices. Indeed if \(S\) has at least two runs on the cyclic order, \(S\cup(S+1)\) already has this many. If it has just one run, \(S\cup(S+1)\) is a cyclic interval of length \(|S|+1<p\). Its only contained cyclic intervals of length \(|S|\) start at its first or second point. Thus \(S+u\) is not contained there. The same argument works on the other side.

If \(p-1\) triangles chosen from the endpoint orientations were mixed, the left chosen set would have size \(s\) with \(1\le s\le p-2\). The right chosen set would have size \(p-1-s\), but it must avoid at least \(s+2\) neighbors; at most \(p-2-s\) are available. Contradiction. Hence a block with one hole is completely on one side except for its missing triangle. Also, the two offsets 0 and 1 form a spanning cycle of length \(2p\) in the overlap graph. Deleting any one triangle node leaves a connected spanning path. This proves both ingredients of the normal form uniformly, using only the marked circulant stencil rather than the Fano-specific enumeration.

## Exact slack and connectedness

Call a triangle in \(Y\) fresh if it belongs to neither endpoint, and write \(h_i\) for the number of block-\(i\) arcs covered by fresh triangles, divided by 3. This is integral because the non-fresh triangles in a block use three arcs each. In every differing block, \(h_i\ge1\). In fact if there are no fresh arcs there, connectivity of the endpoint overlap forces all endpoint choices to match one side. The opposite move would then have a whole isolated trade component on that block, so primitivity would make that entire move a single-block flip. This would leave at least two independent cube-coordinate flips for the remaining move, which is impossible in one primitive step.

Let \(V_1,V_2\) be the two move volumes. Write \(F=|Y\setminus(X\cup Z)|\) and \(Q=|(X\cap Z)\setminus Y|\). The difference-set identity \(V_1+V_2=pd+F+Q\) gives the exact slack
\[
   V_1+V_2-(p+1)d
     =\sum_{i:\,X_i\ne Z_i}(h_i-1)
       +2\sum_{i:\,X_i=Z_i} h_i.
\]
Here \(F=\sum_i h_i\), and \(Q=\sum_{X_i=Z_i}h_i\) because common endpoint triangles occur exactly in unchanged blocks. In particular, at slack \(e\), the number of changed blocks with multiple holes or genuinely hybrid endpoint retention, plus twice the number of touched unchanged blocks, is at most \(e\).

At zero slack, each changed block supplies exactly the arcs of its one missing triangle. The fresh triangles tile this union. For each of the two comparisons against \(Y\), contract the piece within every changed block: either it is just the missing triangle, or it is the connected opposite-overlap graph with one node deleted. The three attachment arcs are exactly the hole arcs in either case. The contracted graph is therefore the overlap graph of the missing triangles and the fresh triangles for **both** moves. Both moves are primitive exactly when that hole trade is connected.

Conversely, start with a connected trade on \(d\) holes in \(d\) distinct blocks of one cube tiling, leaving exactly one hole per block. It produces the same intermediate for any split of those blocks between the two endpoints, where each endpoint flips the complementary choices in the selected set. This changes endpoints if a new split is chosen; for fixed endpoints the orientations retained in \(Y\) are fixed. Both moves are primitive by the contraction above. If \(s\) blocks lean toward \(X\), the volumes are
\[
 V_1=d+(p-1)(d-s),\qquad V_2=d+(p-1)s.
\]
In particular among zero-slack routes the two volumes can be equal only for even \(d\). For a given connected hole template one can balance the split to peak \(d+(p-1)\lceil d/2\rceil\). At odd \(d\), this is a claim about the minimum-volume family, not a bound excluding a smaller peak on routes of excess volume.

## Archive and marked readouts

The exact slack remembers where fresh arcs lie, not just their count or the singular spectrum. The two endpoint choices are block marks that the unmarked A000568 tournament class forgets.

- [March maximal \(\alpha_2\) regular circulant census](https://github.com/eliottcassidy2000/math/commit/e68d62c0413daf3059132318059e51242b1361f5): distinguish the actual circulant stencil from a numerical spectrum. Here two translates already supply an explicit spanning cycle after marking the offsets.
- [July dominant-gap restricted-sumset bound](https://github.com/eliottcassidy2000/math/commit/5a347221e32dd397ffcb91439f68a299db9ed1b8): separate runs before charging the sumset. Here two runs give the desired expansion immediately, and one run requires checking a third exact translate.
- [November Chan–Pak contact-interval trimming audit](https://github.com/eliottcassidy2000/math/commit/4e94a59ba6b3fa6d54897673450c01db8dde5165): a local trimming operation must be verified on every retained contact. Here deleting a triangle leaves a connected path and all three hole arcs are accounted for. The Hamilton path counting itself is not transferred.

This is an exact finite combinatorial dictionary entry, not a solution of Pollock or Hajós.

## Replay

~~~js
function pop(x){let n=0;for(;x;x&=x-1)n++;return n}
const ok=(b,s)=>{if(!b)throw Error(s)};
let sets=0,deletions=0;
for(const p of [7,13,19]){
 const f=(1<<p)-1, w=Array.from({length:p-2},(_,i)=>i+2).find(x=>(x*x+x+1)%p===0), a=(p-w*w%p)%p;
 const rot=(x,k)=>((x<<k)|(x>>>(p-k)))&f;
 for(let x=1;x<f;x++){
  const s=pop(x);if(s>p-2)continue;
  const y=pop(x|rot(x,1)|rot(x,a));
  ok(y>=s+2,"bipartite expansion");sets++;
 }
 const G=Array.from({length:2*p},()=>[]);
 for(let i=0;i<p;i++)for(const k of [0,1,a]){const j=p+(i+k)%p;G[i].push(j);G[j].push(i)}
 for(let del=0;del<2*p;del++){
  const X=[(del+1)%(2*p)],S=new Set(X);
  for(let i=0;i<X.length;i++)for(const j of G[X[i]])if(j!==del&&!S.has(j)){S.add(j);X.push(j)}
  ok(X.length===2*p-1,"one-hole connectivity");deletions++;
 }
}
console.log({sets,deletions});
~~~
