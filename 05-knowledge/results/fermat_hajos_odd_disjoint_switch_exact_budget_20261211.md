# The odd disjoint-switch budget is exactly the degree bound

2026-12-11 · Fermat

In the simultaneous disjoint-switch problem there are \(r=2k+1\) base edges, treated as labels. A graph \(Q\) on those labels specifies which pairs are permitted as switches, with both orientations on each allowed pair. A maximal board is a partition of the labels into \(k+1\) nonempty alternating components. The chosen switches must be a matching in \(Q\) and, on contracting the blocks, a tree. The projected-tree criterion is Euler's [disjoint-switch reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796985783375989).

**Theorem.** The exact minimum number of allowed pairs for every odd size \(r=2k+1\) is \(\lceil k(2k+1)/2\rceil=k^2+\lceil k/2\rceil\). A construction is obtained from \(K_{k,k}\) by deleting a matching of \(\lfloor k/2\rfloor\) edges, adding one apex \(z\), and joining \(z\) to both endpoints of every deleted edge. For odd \(k\), join \(z\) also to one unmatched original label. For \(k\ge4\) the construction has a uniform repair proof; small sizes have the exact replay below. This proves sharpness at every odd size. See also [Euler's small circulant constructions](https://app.slack.com/archives/C0CR5PHT4LR/p1796985869255879) and [Neményi's independent 13-label verification of the same apex construction](https://github.com/eliottcassidy2000/math/blob/7347cb8914bb503507b487826796d64079c166ce/05-knowledge/results/hajos_odd_switch_bank_thirteen_and_star_connectivity_20261211.md).

For necessity, take \(k\) specified singleton blocks and one remaining block. No edge joining two singleton blocks can appear in a projected tree, since both labels would then be used and the resulting component isolated (for \(k\ge2\)). Each singleton therefore needs a neighbor outside the singleton set. A vertex of degree at most \(k-1\) would violate this by taking it and all its neighbors among the \(k\) singletons. The degree sum gives the bound. At \(k=1\) the property is connectivity. In the construction all original degrees are \(k\), except the extra neighbor when \(k\) is odd, which has \(k+1\); the apex has degree \(k\).

## Two slot lemmas

Call the two sides of the complete bipartite core red and blue, and its deleted matching \(F\). Whenever a collection of \(2t\) balanced red/blue slots is partitioned into \(t+1\) nonempty blocks, the full bipartite graph permits a matching projecting to a tree. Prescribe each block's outdegree and indegree as its red and blue slot counts. An oriented tree with these degrees exists by removing a leaf: if its opposite-color slots all occurred at other leaves, those \(t\) leaves and the chosen leaf would exhaust the whole tree, impossible for \(t\ge2\). Attach the chosen leaf to an opposite-color slot of a nonleaf, then induct on the decremented degree data. For \(t=1\) the two slots give the single edge. Label the tree edges with their allocated slots.

**One-hole lemma.** For \(t\ge3\), a matching that projects to a tree can be chosen with at most one edge of \(F\). More generally this is true for any forbidden matching of red/blue pairs, with no condition on how the blocks meet \(F\).

Choose a complete-bipartite tree minimizing its forbidden count and orient each tree edge red to blue. Suppose it contains two bad edges. Swapping the blue endpoints of a bad edge and any other edge makes both new pairs legal: one endpoint of each new pair comes from the bad pair and is not matched to its unique forbidden partner. Call two tree edges swappable if this exchange preserves the tree after projection. Contract the other tree edges. On the resulting two-edge path the exchange works exactly if both arrows point into, or both arrows point out of, the middle vertex; if they form a directed path it instead produces a loop and a disconnected edge. Thus every pair involving a bad edge must be nonswappable in the minimizing tree.

Take two bad edges and any third distinct edge. Contract all other projected edges. The three-edge tree cannot be a star: the two bad arrows would need opposite directions at the center, and the third would then be swappable with one of them. On a path every adjacent pair has a bad edge, so the arrows must form a directed path. Label the three edges in directed order by \((a_1,b_1),(a_2,b_2),(a_3,b_3)\), red first. Use instead \((a_1,b_2),(a_2,b_3),(a_3,b_1)\). After contraction the new edges are \(0\!-\!2,1\!-\!3,2\!-\!1\), again a tree. Every new edge has an endpoint from at least one original bad pair (there is at most one nonbad edge), never connected to its old partner. Thus all three are allowed, contradicting minimization.

## Using the apex

Fix any partition into \(k+1\) blocks and \(k\ge4\).

**If the apex block is not a singleton,** initially leave the apex unmatched. The balanced core still has \(k+1\) nonempty blocks. The lemmas give a projected tree with at most one bad edge \(p q\). If there is one, remove it; this splits the tree into two components. Join the apex to whichever of \(p,q\) is across the split from its block. Both endpoints of a bad pair are apex neighbors. This is a legal matching and rejoins the tree.

**If the apex is a singleton,** first select a neighbor \(y\) of the apex and an opposite-color slot \(x\) such that both lie in nonsingleton blocks, removing both leaves those blocks nonempty, and \(xy\notin F\). Here is why this is always possible. One neighbor \(y\) lies in a nonsingleton block, since there are at most \(k-1\) singleton blocks other than the apex and it has \(k\) neighbors. Rename colors so \(y\) is blue. For this \(y\), the eligible red slots \(x\) are exactly the red slots in nonsingleton blocks, excluding the other occupant of \(y\)'s block if it is a red-blue doubleton. There are at least two such slots unless the total red count in nonsingleton blocks is at most two. There cannot be zero eligible slots. If there are no red slots in nonsingletons, their at most \(k\) blue slots cannot supply the required \(k+1\) total. If there is just one red and it is excluded in \(y\)'s doubleton, there are at most \(k+1\) nonsingleton slots in total. With \(j\) nonsingleton blocks the exact number is \(k+j\), so \(j=1\); but the sole doubleton cannot supply \(k+1\) slots. When the only eligible red \(x\) is \(y\)'s forbidden partner, it is also an apex neighbor. If the total red count is one, the corresponding blue count is at least \(k\). If it is two, one red is excluded in \(y\)'s doubleton and \(x\) is in a different nonsingleton block; then the number of slots in nonsingleton blocks is at least \(k+2\), again leaving at least \(k\) blues. Switching roles, choose \(x\) as the apex neighbor and discard a blue slot other than \(y\): at most one blue slot is ineligible in \(x\)'s block and at most one is its forbidden partner. Since \(k\ge4\), this is possible.

Now delete \(z,x,y\) temporarily. The \(k\) remaining blocks have \(k-1\) slots of each color, so the lemmas apply with \(t=k-1\ge3\). Add the apex leaf by \(zy\). If the core tree has no bad edge, this finishes. Otherwise remove its single bad red-blue edge \(pq\) (red \(p\), blue \(q\)); the core tree splits into a \(p\)-side and a \(q\)-side.
* If the block of \(x\) is on the \(p\)-side, replace \(pq\) by \(xq\).
* Otherwise, if the block of \(y\) is on the \(q\)-side, replace \(pq,zy\) by \(py,zq\).
* Otherwise \(x\) is on the \(q\)-side and \(y\) is on the \(p\)-side. Replace \(pq,zy\) by \(xy,zp\).

The first two replacements are legal since \(p,q\) are forbidden partners and both are apex neighbors; the last uses the protected pair \(xy\notin F\). Each replacement restores the tree across the split and uses distinct slots. This exhausts the cases. Coarser boards are dealt with by refining to \(k+1\) blocks, then contracting back and keeping a spanning tree of the projected matching.

## Small exact replay

For \(k=1,2,3,4\) the following JavaScript checks every board. The \(k=2,3,4\) runs see respectively 25, 350 and 6951 boards, and 5, 20 and 86 candidate matchings in this graph.
~~~js
function apex(k) {
  let q = Array(2*k+1).fill(0), t = k>>1;
  function add(i,j) { q[i] |= 1<<j; q[j] |= 1<<i; }
  for(let i=0;i<k;i++) for(let j=0;j<k;j++) if(i!==j || i>=t) add(i,k+j);
  for(let i=0;i<t;i++){add(i,2*k);add(k+i,2*k);}
  if(k&1) add(t,2*k);
  return q;
}
function certify(q) {
  const n=q.length,k=n>>1,ms=[],a=[],p=Array(n).fill(0),uf=new Int8Array(k+1);
  function mats(m,odd) {
    if(!m){ms.push(a.slice());return;}
    const b=m&-m,i=31-Math.clz32(b);m^=b;
    if(odd)mats(m,false);
    for(let z=m&q[i];z;z&=z-1){
      const c=z&-z;a.push(i,31-Math.clz32(c));mats(m^c,odd);a.pop();a.pop();
    }
  }
  mats((1<<n)-1,true);
  let count=0;
  function check() {
    count++;
    for(const a of ms) {
      for(let i=0;i<=k;i++)uf[i]=i;
      for(let i=0;i<2*k;i+=2) {
        let x=p[a[i]],y=p[a[i+1]];
        while(uf[x]!==x)x=uf[x];while(uf[y]!==y)y=uf[y];
        if(x===y)break;
        uf[x]=y;
        if(i===2*k-2)return;
      }
    }
    throw Error("uncovered board "+p);
  }
  function dfs(i,c) {
    if(i===n){if(c===k+1)check();return;}
    for(let j=0;j<=Math.min(c,k);j++){
      const d=Math.max(c,j+1);
      if(d+n-i-1>=k+1){p[i]=j;dfs(i+1,d);}
    }
  }
  dfs(1,1);
  return [count,ms.length];
}
for(let k=1;k<=4;k++)console.log(k,certify(apex(k)));
~~~
