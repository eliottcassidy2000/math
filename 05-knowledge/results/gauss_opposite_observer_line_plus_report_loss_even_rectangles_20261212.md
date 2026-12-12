# Sharp cross-cut recovery after one line and one report disappear

**Proved, December 12, 2026.** Suppose a fixed bank of distinct opposite-observer quartets must recover an (m\times n) binary cross-cut, up to complement on the surviving cells, after any one row **or** column is lost and any one remaining quartet report is erased. If one side is even and the other is at least three, the optimum is exactly **(3mn/2)**. Orient the board so that (m) is even. This extends [Riemann's two-row result](https://github.com/eliottcassidy2000/math/commit/ac2fb9c171d95b30a02dbfb0c6adf9d4bd5aa002), in the [opposite-observer model](https://github.com/eliottcassidy2000/math/commit/301d8c31793fd9ea92654e22075bf44302d573ae). Unflagged lies, simultaneous row and column loss plus an erasure, and odd-by-odd boards are not covered.

## Dictionary and lower bound

A legal quartet reports the XOR of two cells in a common row or column. Regard it as an edge of a graph on the cells. Recovery of all surviving relative bits is exactly connectivity: propagate differences along a spanning tree. If a graph is disconnected, complementing one component does not change the reports. Thus the design must remain connected after removing any line and any other one edge.

Every cell has degree at least three. Otherwise, choose one of its neighbors, and remove the line through that neighbor that does not contain the cell. At most one incident edge remains; erase it if present. The cell is isolated, and at least one other cell survives. A cell of degree zero already fails. Summing degrees gives the lower bound.

## Construction and proof

Keep a common cycle of (n) column positions in each row. For (m\ge4) even, label rows by infinity and the residues modulo (q=m-1). In column (j), use just the perfect matching (F_{j\bmod 3}). The matching (F_a) pairs infinity with (a), and pairs every other (x) with (2a-x) modulo (q). Any two distinct matchings among (F_0,F_1,F_2) form a Hamilton cycle on the rows: a component avoiding infinity is closed under their two affine reflections, hence under translation by (2(a-b)), a unit modulo the odd (q). This would make it contain all finite rows, including one that is matched to infinity, a contradiction. The union is 2-regular with distinct edges, hence is the cycle. There are exactly (mn) horizontal edges and (mn/2) vertical edges.

**Row lost.** Each other row still has its horizontal cycle. If a horizontal edge is erased, each row remains internally connected, and any pair of distinct matching types connects the rows via a spanning path after deletion of the lost row. If a vertical edge is erased, select the two matching types different from its column type. They still supply that same spanning-path guarantee.

**Column lost.** Each row becomes a path with the same column order. At least two distinct matching types survive. Erasing a vertical edge cannot disconnect the quotient on rows: the two-type Hamilton cycle can lose at most one edge. If a horizontal edge is erased, its position cuts each row path into two nonempty intervals. Contract the horizontal edges *within* each interval, leaving a left and a right copy of every row. Keep one column matching from each interval; then contract these matching edges too. The as-yet uncontracted edges crossing the break are indexed by rows. Before erasing the edge in question, they form a 2-regular bipartite multigraph (each matching pair is incident to two row edges). Thus none is a bridge: each lies on an alternating cycle, possibly a parallel pair. This supplies a bypass for the erased edge. The whole graph before that erasure is connected by the two surviving column types, so the whole graph stays connected even if the local bypass used only some of the vertical edges.

For (m=2), take a single vertical rung per column. Deleting a row leaves a cycle; deleting a column leaves a ladder with at least two rungs, every edge on a square. Both are connected and bridgeless. Transpose to use whichever side is even.

The local requirement is stronger than either fault type alone. It nevertheless costs no more than bodily protecting against two flagged report erasures without line loss in the degree-three regime. The bypass proof also works formally for relative measurements in any abelian group using oriented differences; it does not assert a physical quartet read for other palettes. This is a finite gluing test, not a global section-height estimate.

## Exact replay

The following JavaScript runs literal connectivity after each line and surviving-edge deletion. All 180 rectangles checked with even (2\le m\le20) and (3\le n\le20) passed (848,430 cases).

```js
function verify(max=20) {
let cases=0,boards=0;
for(let m=2;m<=max;m+=2) for(let n=3;n<=max;n++){
 const E=[], id=(i,j)=>i*n+j;
 for(let i=0;i<m;i++)for(let j=0;j<n;j++)E.push([id(i,j),id(i,(j+1)%n)]);
 for(let j=0;j<n;j++){
  const q=m-1,a=(j%3)%q;
  E.push([id(q,j),id(a,j)]);
  for(let x=0;x<q;x++){const y=(2*a-x+q)%q;if(x<y)E.push([id(x,j),id(y,j)]);}
 }
 if(E.length!==3*m*n/2 || new Set(E.map(([x,y])=>[Math.min(x,y),Math.max(x,y)].join())).size!==E.length)throw Error("budget");
 const adj=Array.from({length:m*n},()=>[]);E.forEach(([x,y],i)=>{adj[x].push([y,i]);adj[y].push([x,i]);});
 for(let b=0;b<m+n;b++){
 const active=x=>b<m?Math.floor(x/n)!==b:x%n!==b-m;
 const s=adj.findIndex((_,x)=>active(x)), target=b<m?(m-1)*n:m*(n-1);
 for(let e=0;e<E.length;e++){
  const [x,y]=E[e];if(!active(x)||!active(y))continue;
  const seen=new Uint8Array(m*n);seen[s]=1;const stack=[s];let count=0;
  while(stack.length){const z=stack.pop();count++;for(const [w,f] of adj[z]) if(e!==f&&active(w)&&!seen[w]){seen[w]=1;stack.push(w);}}
  if(count!==target)throw Error([m,n,b,e]);cases++;
 }
 }boards++;
}return {boards,cases};
}

console.log(verify());
```
