# The three-block Hamming exchange quotient and its primitive trades

Use the [three independent projective-line model](https://github.com/eliottcassidy2000/math/commit/6ecf88bb1d8ea55c5cec32331444fc58c5c73fd2): every minimum fill of C³ is a tiling of [9]³ by axis lines, and each tile carries a 15-triangle minimum nonagon fill. Continuing [Hardy's unlabeled reconstruction](https://github.com/eliottcassidy2000/math/commit/e4a0a5c403ace8d8584ce85eac5ee61c8afd18fd) and [Heraclitus's octagon trade circuit](https://github.com/eliottcassidy2000/math/commit/c433e6cb0a07a0f36cd783f573f54a020b2c5b5e), there are two intrinsic graphs and a binary dependence criterion.

## The unlabeled tiling quotient

In the six-replacement graph, the connected components are exactly tilings. On those 1,533 components, join two if some representatives have exchange cost at most 135. **The quotient is three 9-cubes glued pairwise at their poles**, with the three pure tilings as the gluing vertices. It has 6,912 edges and full automorphism group (S₉)³ ⋊ S₃, also the full isometry group for the minimum direct cost between components.

To prove this, first note that the minimum direct cost between two components is 15 times their number of nonshared tiles on either side, or (15/9) times the number of points whose direction changes. Indeed the common tiles can be filled identically, and no triangle in a changed tile occurs in any other tile of the other tiling (different directions, or different fixed coordinates). A palette {i,j} gives one bit per slice perpendicular to the remaining axis. Changing one bit relabels 81 points and costs exactly 135. Thus a single palette gives a Hamming cube with its two pure tilings as poles.

Distinct mixed palettes share one direction. If their private directions occupy a and b of their respective nine slices, a,b in [1,8], their disagreement is 81(a+b)−9ab: one slice from each palette intersects in nine points, and the two private directions still disagree at those points. The minimum is 153 points at a=b=1. Therefore the cheapest direct exchange between two different mixed palettes costs **255** (243 pairs attain it), though a path through a pure component can use smaller steps.

The pure vertices have degree 18 rather than nine, hence are intrinsic. Removing them leaves the three connected punctured cubes, each labeled by its pair of adjacent pure vertices. Automorphisms fixing the three poles are the independent coordinate permutations of the three cubes (a cube automorphism fixing a pole is determined by how it permutes the neighbors there). Arbitrary permutations of the three poles lift by permuting axes. The distinct-palette formula depends only on the two private slice counts; hence these same automorphisms preserve every minimum direct cost.

## A physical trade is a circuit exactly when its tile-incidence graph is connected

Consider two fills that agree on their shared tiles. Construct the bipartite graph of the changed tiles, joining an old and new tile if they share a boundary word. The binary zero-boundary subsets of the physical difference are **exactly the unions of whole connected components** of this graph, with each vertex interpreted as its full 15-triangle fill.

In fact different changed tiles share no auxiliary point. For tiles in different directions, an auxiliary point is one edit from a unique boundary word (the code has distance three), and its error identifies one of the two directions, never both. For tiles in the same direction but different fibers, the frozen coordinates differ. Within the same fill the tile sets are disjoint. A zero-boundary subset of the difference must therefore induce, separately in each tile, a subfill whose only possible remaining boundary is on the nine nonagon flags. Those flags form a binary circuit, so the boundary of a tile subfill is empty or all nine. The 15 triangles of the minimum fill itself have no nonempty zero-boundary subset (deleting it would shorten a minimum); consequently the subfill is empty or full. At a shared flag, parity now forces the two intersecting tiles to have the same choice. This proves both directions and the precise decomposition.

In a single changed 9×9 slice the incidence graph is K_(9,9). Hence its 135-for-135 switch is a **single binary circuit on 270 triangles**, for every choice of before/after local nonagon fills. It is not a sequence of smaller zero-boundary exchanges using only those triangles. This is stronger than merely being the first intertiling edge.

## Local recovery still works in the product

A fixed tiling's six-replacement graph is the Cartesian power G^81 of Hardy's 108-fill graph G. The factors are intrinsic without invoking labels. Call an edge matching-type if it is in no triangle, and rook-type otherwise. In G an incident matching–rook pair is on no common four-cycle: such a cycle would need two matching edges joining the same two rook blocks, which is impossible. In the product every incident pair in different coordinates is on a four-cycle. Identify edges by the transitive closure of (i) opposite sides of any four-cycle and (ii) incident matching–rook pairs on no common four-cycle. Both rules preserve the product coordinate. Within a copy of G, rule (ii) links every rook edge to the matching edges at both endpoints, hence all its edges by connectedness. Rule (i) links parallel copies across all frozen coordinates. Thus each factor and its affine plane can be recovered. The component's full graph group is AGL(2,3)^81 ⋊ S₈₁: each automorphism permutes the recovered coordinate classes, then acts independently on their factor graphs.

These claims concern the direct-sum shortened code. In particular the absence of shared auxiliary points uses disjoint blocks; it does not assert the same circuit decomposition for interacting projective directions in the full Hamming code.

## Replay

The script checks all 1,174,278 quotient pairs by the formulas and 31,736 of them by direct 729-point comparison.

```js
const q=9, max=1<<q, one=(1<<q)-1, V=[];
for(let i=0;i<3;i++)V.push({a:i,b:i,m:0});
for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)
  for(let m=1;m<one;m++)V.push({a,b,m});
const weight=Array.from({length:max},(_,m)=>m.toString(2).replace(/0/g,"").length);
const pts=Array.from({length:q**3},(_,i)=>[Math.floor(i/(q*q)),Math.floor(i/q)%q,i%q]);
const value=({a,b,m},v)=>a===b?a:((m>>v[3-a-b])&1)?b:a;
const color=V.map(w=>pts.map(v=>value(w,v)));
const cols=V.map(w=>[...new Set([w.a,w.b])]);
const n=V.length, deg=Array(n).fill(0);let edges=0, crossMin=Infinity, crossPairs=0, samples=0;
const privateCount=(w,c)=>c===w.a?q-weight[w.m]:weight[w.m];
for(let i=0;i<n;i++)for(let j=0;j<i;j++){
  const x=V[i],y=V[j];let dif;
  if(y.a===y.b){
    const c=y.a;
    dif=(cols[i].includes(c)?x.a===x.b?0:q-privateCount(x,c):q)*q*q;
  }else if(x.a===y.a&&x.b===y.b)dif=q*q*weight[x.m^y.m];
  else{
    const a=cols[i].find(c=>!cols[j].includes(c)),b=cols[j].find(c=>!cols[i].includes(c));
    const r=privateCount(x,a),s=privateCount(y,b);
    dif=q*q*(r+s)-q*r*s;
    crossMin=Math.min(crossMin,dif);crossPairs++;
  }
  if(dif===q*q){edges++;deg[i]++;deg[j]++;}
  if((i+101*j)%37===0){
    const found=color[i].filter((x,t)=>x!==color[j][t]).length;
    if(found!==dif)throw Error("direct distance");
    samples++;
  }
}
if(n!==1533||edges!==6912||deg.some((d,i)=>d!==(i<3?18:9))||crossMin!==153||crossPairs!==780300)throw Error("quotient graph");

```
