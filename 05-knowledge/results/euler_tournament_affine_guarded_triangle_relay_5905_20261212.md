# A 5,905-read affine quartet bank for the transitive fiber

Use the [44-read chart for an eleven-point line](gauss_tournament_rooted_quartet_permutation_fiber_20261212.md). After normalization by the root, the difference of two orders giving the same data is a permutation graph. The local chart forces its color to be constant on the entire set of edges within each affine line of AG(2,11). There are 132 lines. Write a line as d:k, where k=y-d*x for d<11, and k=x for d=11.

## The relay gadget

Three affine lines meeting at three distinct corners have six chosen labels: the three corners, followed by one ear on each of the three sides. Nine pairs are on the three side lines, and the other six are guard pairs. If the side lines all have one color and the guard pairs the opposite color, the resulting permutation graph would contain either a 3-sun or its complement. The complement is the net graph: a triangle with one leaf at each vertex. Orient the triangle transitively; its middle vertex has one incoming and one outgoing core edge. The induced paths to its leaf demand both core edges have the same direction relative to that vertex, a contradiction. Permutation graphs and their complements admit transitive orientations. Thus three side flips tied by two probes are forced to equal six already-equal guard flips.

Anchor the 30 lines below. Their intersection graph is connected (several different directions remain intact enough that every line meets a line of another selected direction). A spanning tree of that intersection graph costs 29 cross-line probes. At any shared vertex the probe can use arbitrary different incident comparisons, one from each line, because the line's flip is already uniform. No common marked pentagon needs to carry all intersections.

Take the following remaining 34 triples in their listed order. The first 32 have guards in the anchor bank. The last two use already-decoded lines. All 132 lines are present exactly once as anchors or signal sides. Hence the read bank costs 44*132+29+2*34 = **5,905**.

## All-order amplification

Put this chart on each 121-element affine line of AG(d,121), using any linear identification with AG(2,11) as a set of labels. Each line has one residual flip after its 5,905 reads. Its line intersection graph is connected for d>=2 (a cross line intersects two disjoint lines). Tie these flips with one probe per spanning tree edge. With N=binom(121^d,2), this gives (5906/7260)N-1 reads (also on a single line). The transitive promise is essential.

## Lower bound for augmenting fixed local charts

Collapse lines to their flip variables. Every proper relay component must contain at least three lines: one clique, two disjoint cliques, and two cliques sharing one vertex are all permutation graphs. When it has three lines, the single-component test requires them to form a nonconcurrent triangle. Three concurrent lines give cliques around a universal vertex; a chain of three cliques is the bull graph with true twins. For the bull with edges 01,12,13,23,34, the orders (0,3,2,1,4) and (1,0,2,4,3) witness its permutation representation. Cloning vertices into true twins preserves such a representation by using opposite internal orders. Thus at least 132-44=88 cross-line probes are necessary in this architecture, for a total of 5,896. This is a template-specific lower bound, not a lower bound on arbitrary quartet banks.

## Certificate and replay

```js
const A=["0:1","0:2","0:3","0:4","0:5","0:6","0:7","0:8","0:9","0:10","1:0","1:2","1:3","1:4","1:5","1:6","1:7","1:8","1:9","1:10","2:0","2:1","2:2","2:3","2:4","2:5","2:6","2:7","2:8","2:10"];
const R=[{"T":[[3,6],[5,8],[9,6]],"V":[[10,3],[0,6],[6,5],[2,1],[3,1],[8,1]]},{"T":[[3,3],[5,9],[9,3]],"V":[[8,5],[0,3],[7,0],[5,7],[4,7],[9,7]]},{"T":[[3,9],[5,3],[9,5]],"V":[[3,7],[8,0],[5,6],[9,3],[0,3],[1,3]]},{"T":[[3,7],[5,10],[9,9]],"V":[[4,8],[7,6],[3,3],[2,2],[5,2],[9,2]]},{"T":[[3,2],[5,4],[9,10]],"V":[[10,10],[6,9],[4,2],[9,7],[5,7],[7,7]]},{"T":[[3,5],[7,10],[11,9]],"V":[[7,4],[9,10],[9,7],[6,1],[3,9],[9,4]]},{"T":[[3,8],[7,7],[11,10]],"V":[[3,6],[10,5],[10,0],[5,1],[0,7],[10,6]]},{"T":[[3,4],[7,6],[11,3]],"V":[[5,8],[3,2],[3,5],[6,0],[9,3],[3,8]]},{"T":[[3,1],[7,9],[11,7]],"V":[[9,6],[7,0],[7,3],[10,9],[2,1],[7,6]]},{"T":[[3,10],[7,4],[11,6]],"V":[[7,9],[6,6],[6,2],[2,5],[9,1],[6,9]]},{"T":[[7,1],[8,3],[9,8]],"V":[[9,9],[2,4],[6,7],[4,7],[3,5],[5,9]]},{"T":[[7,0],[8,5],[9,2]],"V":[[6,9],[10,4],[3,7],[8,1],[4,4],[7,10]]},{"T":[[7,3],[8,10],[9,7]],"V":[[4,9],[9,0],[3,1],[6,1],[2,4],[10,9]]},{"T":[[7,8],[8,1],[9,1]],"V":[[7,2],[9,5],[0,1],[10,1],[4,0],[5,2]]},{"T":[[7,5],[8,6],[9,4]],"V":[[10,9],[6,3],[2,0],[8,6],[1,3],[9,8]]},{"T":[[7,2],[8,9],[9,0]],"V":[[4,8],[1,9],[9,4],[5,4],[3,0],[7,8]]},{"T":[[4,8],[5,5],[6,4]],"V":[[3,9],[2,5],[1,10],[4,2],[6,2],[7,2]]},{"T":[[4,9],[5,6],[6,1]],"V":[[3,10],[4,3],[5,9],[2,6],[0,6],[10,6]]},{"T":[[4,6],[5,7],[6,10]],"V":[[10,2],[9,9],[8,3],[0,6],[2,6],[3,6]]},{"T":[[4,1],[5,2],[6,5]],"V":[[10,8],[9,4],[8,9],[7,7],[1,7],[4,7]]},{"T":[[4,5],[5,1],[6,0]],"V":[[4,10],[8,4],[1,6],[5,3],[7,3],[6,3]]},{"T":[[4,7],[8,0],[10,3]],"V":[[10,3],[8,6],[4,10],[7,2],[9,6],[5,9]]},{"T":[[4,0],[8,7],[10,9]],"V":[[1,4],[4,5],[10,10],[0,0],[8,5],[3,6]]},{"T":[[4,10],[8,8],[10,8]],"V":[[6,1],[4,4],[0,8],[3,0],[5,4],[1,7]]},{"T":[[4,4],[8,2],[10,5]],"V":[[6,6],[9,7],[4,1],[2,1],[1,10],[10,6]]},{"T":[[4,3],[8,4],[10,0]],"V":[[8,2],[6,5],[2,9],[5,1],[7,5],[3,8]]},{"T":[[6,9],[10,7],[11,1]],"V":[[6,1],[1,4],[1,6],[7,7],[9,9],[1,1]]},{"T":[[6,6],[10,6],[11,5]],"V":[[0,6],[5,3],[5,1],[1,1],[3,3],[5,5]]},{"T":[[6,7],[10,1],[11,8]],"V":[[7,5],[8,0],[8,4],[9,6],[2,10],[8,5]]},{"T":[[6,3],[10,2],[11,0]],"V":[[3,10],[0,3],[0,2],[9,2],[10,3],[0,4]]},{"T":[[6,2],[10,10],[11,4]],"V":[[9,1],[4,4],[4,6],[8,6],[6,4],[4,2]]},{"T":[[6,8],[10,4],[11,2]],"V":[[1,3],[2,9],[2,2],[10,2],[6,9],[2,5]]},{"T":[[3,0],[4,2],[5,0]],"V":[[9,5],[0,0],[2,10],[4,1],[8,1],[9,1]]},{"T":[[0,0],[1,1],[2,9]],"V":[[10,0],[1,0],[3,4],[0,0],[0,1],[7,1]]}];
const mod=x=>(x%11+11)%11;
const inv=x=>{for(let i=1;i<11;i++)if(mod(i*x)===1)return i;throw Error("zero denominator");};
function key(a,b){
  const x=mod(b[0]-a[0]),y=mod(b[1]-a[1]);
  if(x===0&&y===0)throw Error("duplicate vertex");
  const d=x?mod(y*inv(x)):11;
  return d+":"+(d===11?a[0]:mod(a[1]-d*a[0]));
}
const live=new Set(A);
if(live.size!==30)throw Error("anchor count");
for(const {T,V} of R){
  const G=new Set(T.map(([d,k])=>d+":"+k));
  if(G.size!==3||[...G].some(x=>live.has(x)))throw Error("signal repetitions");
  const groups=[[0,1,3],[0,2,4],[1,2,5]];
  const signal=new Set;
  for(const group of groups){
    const [i,j,k]=group;
    const s=key(V[i],V[j]);signal.add(s);
    if(s!==key(V[i],V[k])||s!==key(V[j],V[k]))throw Error("ear placement");
  }
  if(signal.size!==3||[...signal].some(x=>!G.has(x)))throw Error("side keys");
  for(const [i,j] of [[0,5],[1,4],[2,3],[3,4],[3,5],[4,5]])
    if(!live.has(key(V[i],V[j])))throw Error("guard not yet forced");
  for(const s of signal)live.add(s);
}
if(live.size!==132||R.length!==34)throw Error("incomplete line partition");
console.log(44*132+A.length-1+2*R.length);
```
