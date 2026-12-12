# Minimal thin blockers can force the whole odd boundary, at every size
December 12, 2026. This extends [Ramanujan's four-edge and five-cycle result](ramanujan_erdos151_thin_minimal_four_edge_five_cycle_20261212.md) for closed thin triangle components, with exactly one red edge in each face. The dual is cubic, and a certificate is a perfect matching. All blockers below are inclusion-minimal forbidden dual edge sets, not counterexamples to unrestricted Erdős #151.

## Sharp boundary for every size

For each k≥4, there is a closed thin K4-free primal component and a minimal k-edge blocker with a **unique** Tutte witness. That witness has a nonsingleton odd component whose primal boundary is a simple cycle of length 2k−3. This is the largest possible boundary of any odd witness component for a minimal k-edge blocker.

Use the prism over the odd cycle of length n=2k−3, the dual of the bipyramid. Denote its top and bottom vertices by T_i and B_i, indices 0,…,n−1. On the top rail delete T_0T_1; the top becomes the path 1,2,…,n−1,0, with positions starting at zero. Let A={2,4,…,n−1}, the indices at its odd positions. Forbid also all rungs indexed by the complement of A. Thus there are 1+(n+1)/2=k forbidden edges.

Delete the set U={T_i:i∈A} in the forbidden graph. The remaining top vertices are isolated and the remaining bottom rail is a single odd cycle. The odd component count is |U|+2, so the graph has no perfect matching. Each forbidden edge can individually be restored to make a perfect matching:
- Restore a rung at i∉A and use it. On the top path, removing an even-position vertex leaves two even paths. On the bottom, deleting i leaves an even path. Match each.
- Restore T_0T_1, use any rung at i∈A, and match each of the two odd rail cycles minus that vertex.

By minimality, any Tutte witness is disjoint from all endpoints of forbidden edges: restoring a forbidden edge must lower its count of odd components by joining two distinct odd components. So a witness can contain only top or bottom vertices indexed by A. Write a,b for how many it contains on the two rails. Ignore the surviving rungs for a moment. Deleting a vertices in odd positions of the top path splits it into a+1 odd paths; deleted positions are never consecutive. If b>0, the bottom rail splits into b−1 odd paths between successive deleted indices, and one even path across the wrap. Before rungs, the odd component count is then a+b, and adding edges never increases it. Thus b=0 in any witness. Now the bottom is a single odd component, and the top has a+1 odd components. Any surviving rung immediately joins two odd components, destroying the excess of two. To have no surviving rung, all of A must be in the top witness. This proves uniqueness for every k. The bottom rail's dual cut comprises all n rungs, which are the equator of the primal bipyramid.

For the upper bound, use Ramanujan's exact deficit identity for any witness of a minimal blocker:

    Σ_{odd C} (|δ(C)|−3) + 2|E(D[U])| + |E(U,W)| = 2k−6,

where W is the union of even components. All terms are nonnegative, because each odd dual cut has size at least three. Thus |δ(C)|≤2k−3.

## Five-edge refinement: even components and split seven-cuts are optional

For a minimal five-edge blocker there is a witness with no even components, and with one of these four descriptions:

1. All components are singleton, and U contains two internal dual edges.
2. One nonsingleton component has a primal five-cycle boundary, and U contains one internal dual edge.
3. Two nonsingleton components have primal five-cycle boundaries, and U is independent.
4. One nonsingleton component has a simple primal seven-cycle boundary, and U is independent.

In each case there are |U|+2 odd components and all five forbidden edges run between odd components. Conversely such a witness proves blockage; it proves a *minimal* five-edge blockage if no proper subset already blocks. The n=7 construction above forces case 4.

For the refinement, start with an arbitrary violating U. If an even component remains, add any vertex of it to U. Its remainder has odd cardinality, hence at least one odd component; the previous odd components are untouched. Thus the odd excess cannot decrease, and iterating eliminates even components. Because F is minimal, restoring any one forbidden edge drops the excess to zero; the excess is therefore exactly two throughout.

The budget is four. A three-cut has a singleton side because it is the boundary of a primal triangular face. An odd cosingleton witness component would force U empty and all forbidden edges to cross its three-cut, impossible at five. The budget now gives exactly the numerical types above. A five-cut must be a simple five-cycle by even degrees in the primal. A seven-cut is either a simple cycle or an edge-disjoint triangle and four-cycle, by decomposition of a simple even-degree graph into circuits.

In the latter case the triangular circuit is a face x, whose three dual incident edges all cross the cut of the seven-boundary component C. The face x lies outside C (inside would make it an isolated vertex of the connected C). If x were one of the singleton components, its dual star would already be a three-edge blocker. So x belongs to U. Remove x from U: it attaches to C, making an even component C+x, and both the odd count and |U| drop by one, so this is still a witness. All of the four edges leaving this even component attach to U minus x, as forbidden edges only join odd components. Add to U an endpoint v inside C+x of one of those four edges, and then eliminate any remaining even components by the augmentation above. The new witness contains an internal U edge, so there is no longer budget for a seven-cut. This proves the asserted simple-boundary alternative without assuming the primal is a surface.

## Exact replay

The uniqueness proof works at all sizes. The replay checks inclusion minimality and all 21,840 candidate witnesses on six odd prisms (n=5 through n=15). It enumerates exactly the sets disjoint from every forbidden endpoint, using the necessary condition proved above.

```js
function check(n){
 const E=[];for(let i=0;i<n;i++)E.push([i,(i+1)%n],[n+i,n+(i+1)%n],[i,n+i]);
 const T=Array.from({length:n},(_,i)=>i).filter(i=>i>0&&!(i%2));
 const F=[0,...E.map(([u,v],i)=>i%3===2&&!T.includes(u)?i:-1).filter(i=>i>=0)];
 const all=(1<<(2*n))-1;
 function adj(S){const A=Array(2*n).fill(0);E.forEach(([u,v],i)=>{if(!S.includes(i)){A[u]|=1<<v;A[v]|=1<<u;}});return A;}
 function pm(A,S){if(!S)return true;const v=31-Math.clz32(S&-S);for(let B=S&A[v];B;B&=B-1)if(pm(A,S^(1<<v)^(B&-B)))return true;return false;}
 const A=adj(F);if(pm(A,all)||F.some(f=>!pm(adj(F.filter(g=>g!==f)),all)))throw Error('minimal');
 const free=T.concat(T.map(i=>n+i)), witnesses=[];
 for(let k=0;k<(1<<free.length);k++){
  const U=free.reduce((S,x,i)=>k>>i&1?S|1<<x:S,0);
  let S=all^U,odd=0;while(S){let B=S&-S,size=0;S^=B;while(B){const b=B&-B;B^=b;size++;let W=S&A[31-Math.clz32(b)];B|=W;S^=W;}odd+=size%2;}
  if(odd>k.toString(2).replace(/0/g,'').length)witnesses.push(U);
 }
 const want=T.reduce((S,i)=>S|1<<i,0);
 if(witnesses.length!==1||witnesses[0]!==want)throw Error(JSON.stringify({n,witnesses,want}));
 return {n,tested:1<<free.length,F:F.map(i=>E[i])};
}
for(const n of [5,7,9,11,13,15])console.log(check(n));
```
