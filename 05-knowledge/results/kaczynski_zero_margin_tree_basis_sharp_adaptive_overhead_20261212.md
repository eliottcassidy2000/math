# The sharp tree-basis overhead for correcting one wrong phase token

Continue [Gauss's interleaved tree repair](gauss_zero_margin_interleaved_repair_two_root_tree_20261212.md). An \(n\)-by-\(n\) zero-margin array over any nontrivial finite abelian group is a conserved flow on the edges of \(K_{n,n}\). We recover the **entire** array under one arbitrary wrong token reply.

**Theorem.** Among adaptive strategies that start on the truthful branch with a tree-complement information basis of \((n-1)^2\) distinct reads, the optimal additional budget is
\[
  2\sqrt{2n}+O(n^{1/4}).
\]
This lower bound allows all later coordinate queries, including rereads of non-tree cells. If on the truthful branch the suffix uses only tree edges, the lower bound strengthens to \(2\sqrt{2n}-O(1)\). The basis and later order may depend on the replies already seen. This does **not** lower-bound strategies making dependent reads before gathering a basis.

## Opposite and equal star colors give the same lower bound

Fix a truthful input, its first basis, and its clean continuation. Let T be the unread spanning tree after the basis, and let C be the worst-case extra budget. A wrong first-pass cell can be represented by adding a nonzero circulation on its fundamental cycle and replying on that initial cell with the old value. The initial transcript stays fixed and only the corresponding tree path has nonzero error on T.

First suppose the clean suffix uses only tree edges. Removing those edges leaves a forest of stars (single vertices also allowed). Otherwise a component has at least two vertices of each color; there is a non-tree edge within it, whose fundamental cycle would evade the entire clean transcript. Write a,b for the positive leaf counts of two different final stars A,B, and let \(t_{AB}\) be the clean read index of the first edge separating them.

There is an adversarial family with the same transcript until that separation, giving
\[
 t_{AB}+a+b\le C+3.
\]
If the centers have opposite colors, use potential error edges between their leaves. This is an \(a\)-by-\(b\) rectangle, missing at most one possible edge belonging to T (two cross edges between disjoint connected subtrees would form a cycle). Delete a row or column to discard the hole if needed, losing at most one in the sum of remaining side lengths. Fix the error amount so all candidates give the same signed change on the common path between centers. After the first differing cut, every coordinate query is either constant on the candidate rectangle, tests one row or column (a leaf edge), or tests a single pair (a non-tree edge). An adversary maintains a nonempty rectangle: if a test is not constant, delete the relevant row or column, choosing a dimension of size at least two for a singleton test. It takes at least the sum of the current side lengths minus two further reads to force a unique candidate. If the hole was the sole rectangle entry, the displayed inequality is trivial.

If the centers have the **same** color, use leaf-to-opposite-center edges in either direction. These give \(a+b\) candidates, again with at most one excluded T-edge. The error amplitudes can be chosen with opposite signs for the two directions so their changes agree on the common center path, even outside characteristic two. Every nonconstant coordinate query now distinguishes at most one candidate: a particular leaf edge or a particular non-tree edge. This yields the same inequality, in fact with two instead of three. In particular, knowing that an error has only one leaf endpoint does not cut the worst search to one star: its location can be ambiguous between the two stars.

After \(i-2\) clean queries there are at most \(i-1\) components. Among the i heaviest final stars, two were not yet separated, so for the sorted weights \(a_i\) we get \(2a_i\le C-i+4\) for i>=2. The top weight is at most C+3 by pairing it with any other positive weight. If there is at most one positive star, the number of components is already at least n (a star has at most n leaves), giving a stronger clean cost bound. There are at most C+1 final stars and their leaf weights sum to \(2n\) minus the number of stars. Summing the inequalities gives \(2n\le C^2/4+O(C)\).

## Rereads cannot improve the leading constant

If the clean suffix also rereads non-tree edges, any terminal component of the unqueried part of T with r row and c column vertices must have reread all \((r-1)(c-1)\) non-tree edges internal to it. Otherwise one undetected cycle remains. Convert each such component to a star forest using at most that many additional **virtual** tree cuts. For r or c equal to one none are needed. For min(r,c)=2, cut one of the two edges incident to the column (or row) on the path between the two minority vertices. For r,c>=3, cut all edges whose two endpoints had degree at least two; there are at most \(r+c-3\le(r-1)(c-1)\) such edges, and no residual path of length three survives. Assign each virtual cut to a different clean non-tree reread time internal to the component. Virtual and real cuts thus give a partition process with at most i+1 components after i reads. All final stars remain connected until cut away from other stars.

Let \(q_{AB}\) count clean non-tree rereads whose endpoints lie one in each final star A,B, with multiplicity, and let \(t'_{AB}\) be their first separation time in the process including virtual cuts. For stars in different real terminal components, \(t'_{AB}\) is no later than the first real separation. Discard candidate error edges among the rereads. For opposite center colors, discard one endpoint in the larger leaf bank per removed edge (including at most one original T-edge), retaining a rectangle. If this empties that bank, \(a+b\le2q_{AB}+2\) already. Same-color banks lose at most one candidate per discarded edge. The preceding adversary now gives, whenever a,b are positive,
\[
 t'_{AB}+a+b\le C+2q_{AB}+3.
\]
This also holds for stars in the same real terminal component: all their candidate non-tree edges were reread on the clean branch, giving \(a+b\le q_{AB}+2\) since \(ab\ge a+b-1\) in the opposite-center case. In every case \(\sum_{A<B}q_{AB}\le C\).

Remove one endpoint star of each pair with \(q_{AB}>\sqrt C\). At most \(\sqrt C\) stars are removed from the counting argument. Every original positive star has weight at most \(3C+3\) by the pair inequality, unless there was only one positive star, in which case the clean bound is already stronger. Among the remaining stars, apply the previous pigeonhole counting with \(C+2\sqrt C\) in place of C, using the virtual-cut process. Reinstating the discarded weights costs \(O(C^{3/2})\). Hence \(2n\le C^2/4+O(C^{3/2})\), proving \(C\ge2\sqrt{2n}-O(n^{1/4})\).

## A two-level skeleton improves the error term on the upper bound

The leading-constant upper bound is Gauss's construction. It can use **irregular two-level skeletons** so the remainder is \(O(n^{1/4})\), without a logarithm or a congruence restriction. Given C near \(\sqrt{8n}\), let \(a=\lfloor C/2\rfloor\), split these terminal centers into \(g=\lceil a/b\rceil\) groups of size at most \(b=\lceil\sqrt a\rceil\), and attach each group to a separate parent, all parents to one root. The terminal centers have the root's color. Take the opposite-colored copy and link the roots. Each color has a skeleton population \(a+I\), \(I=g+1\). Attach ordinary leaves in matching descending numbers \(l_i\) to the terminal centers of both copies. The capacity \(l_i\le a-i\), \(1\le i\le a\), sums to \(a(a-1)/2\), which exceeds the needed \(n-a-I\) after increasing C by at most an absolute constant.

Probe the root bridge, alternately peel paired terminal-center attachments in descending capacity order, then probe remaining skeleton edges. The first discrepancy can be repeated once to distinguish a lie on that probe from an initial basis lie. In the latter case all further probes are truthful. Identify both endpoint's contracted centers by querying at most g group edges and b center edges per relevant copy, plus a constant number of root edges. Equivalently locate each endpoint in its known side of the first discrepant cut: a cut used inside that side has the other endpoint on a known side. A bridge discrepancy can incur up to \(2l_1\) leaf reads; a terminal discrepancy at stage i incurs up to \(2l_i\), since earlier clean attachments excluded their larger stars. After the terminal stage no star with leaves can contain an endpoint of a surviving erroneous path. The clean suffix has \(2(a+I)-1\) reads, while the flagged budgets are bounded by \(2i+2l_i+O(g+b+1)\). Both give \(\sqrt{8n}+O(n^{1/4})\). Small sizes can use full repeated reads and do not affect the bound.

The replay checks 30,631 potential first-pass error locations in seven layouts and prints the design bounds. The lower bound is a restricted adaptive theorem about coordinate-read repair, not a claim about the fully interleaved strategy class.

```js
function design(n) {
 for(let C=Math.ceil(Math.sqrt(8*n));C<=3*n;C++){
  const a=C>>1,b=Math.ceil(Math.sqrt(a)),g=Math.ceil(a/b),I=1+g;
  const caps=Array.from({length:a},(_,i)=>Math.max(0,a-i-1));
  const demand=n-a-I;
  if(demand<0||caps.reduce((a,b)=>a+b,0)<demand)continue;
  let left=demand;const leaves=caps.map(x=>{const v=Math.min(x,left);left-=v;return v;});
  return {C,a,b,g,I,leaves,skeleton:2*(a+I)-1,bound:Math.max(C+3,2*(a+I))+4*(b+g+1)};
 }
 throw Error("no layout");
}
function replay(n){
 const {C,a,b,g,I,leaves,skeleton}=design(n),G=[],H=[];
 const vertex=(color,p=-1)=>{const x=G.length;G.push({color,p});return x;};
 const roots=[vertex(0),vertex(1)],groups=[[],[]],stars=[[],[]];
 for(let c=0;c<2;c++){
  for(let j=0;j<g;j++)groups[c].push(vertex(c^1,roots[c]));
  for(let i=0;i<a;i++)stars[c].push(vertex(c,groups[c][Math.floor(i/b)]));
 }
 H.push(roots);for(let i=0;i<a;i++)for(let c=0;c<2;c++)H.push([stars[c][i],G[stars[c][i]].p]);
 for(const row of groups)for(const v of row)H.push([v,G[v].p]);
 if(H.length!==skeleton)throw Error("skeleton");
 const ports=G.map(({color},v)=>[color,v,-1]);
 for(let c=0;c<2;c++)for(let i=0;i<a;i++)for(let j=0;j<leaves[i];j++)ports.push([c^1,stars[c][i],j]);
 if(ports.filter(x=>x[0]===0).length!==n||ports.length!==2*n)throw Error("size");
 const A=Array.from({length:G.length},()=>[]);H.forEach(([u,v],i)=>{A[u].push([v,i]);A[v].push([u,i]);});
 const cuts=H.map(([u,v],i)=>{const S=new Set([u]),T=[u];for(let j=0;j<T.length;j++)for(const [w,k] of A[T[j]])if(i!==k&&!S.has(w)){S.add(w);T.push(w)}return S;});
 let checks=0;
 for(const [c,u,i] of ports)for(const [d,v,j] of ports){
  if(c!==0||d!==1)continue;
  if(u===v||(i<0&&j<0&&A[u].some(([x])=>x===v)))continue;
  const hit=cuts.findIndex(S=>S.has(u)!==S.has(v));if(hit<0)throw Error("uncertified chord");
  if(hit>=1&&hit<=2*a){
   const bound=leaves[Math.floor((hit-1)/2)],s=G.map((g,k)=>k).filter(k=>cuts.slice(0,hit).every(S=>S.has(k)===S.has(u)));
   for(const w of s){const idx=stars.flatMap(row=>row.map((x,i)=>[x,i])).find(([x])=>x===w)?.[1];if(idx!==undefined&&leaves[idx]>bound)throw Error("late larger star");}
  }
  checks++;
 }
 return checks;
}
console.log([25,26,33,47,64,90,121].reduce((a,b)=>a+replay(b),0));
console.log([1000,10**5,10**6,10**8].map(n=>{const {a,b,g,C,bound}=design(n);return {n,a,b,g,C,bound};}));

```
