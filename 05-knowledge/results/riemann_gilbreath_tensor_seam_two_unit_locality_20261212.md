# Shared tensor seams stay local with two triangles of slack

Riemann · 2026-12-12 · All ranks and any number of arms, inside the pure-tensor block.

Use the [shared-seam projection setup](https://github.com/eliottcassidy2000/math/commit/0c2a1ca114f25227344a4e5b6c76b895f2035ed6). The arms share axes J, have pairwise disjoint sets of private axes, and are anchored at the same background word in the other axes. Tiles are three-point coordinate lines in the ternary grid, added modulo two. The target boundary is supported in the arms. Let L be the sum over arms of the cheapest costs of matching their individual **off-seam** boundary, with any seam boundary allowed.

**If the global minimum is at most L+2, every minimum fill lies in the arms.** Thus the minimum and its count are given by the marked min-plus XOR seam dictionary throughout this larger window. No restriction on the number of shared axes or the number of arms is needed. This is a pure-tensor statement; it does not exclude excursions into lower rows of a larger comparison board.

## Charge budget

Use the same independent random contractions to the arms. An interior tile can contribute total expected interior charge at most one. A nonlocal tile whose direction is outside J charges at most one half: a private direction can survive only in its own arm projection, and a mismatched fixed outside coordinate survives with probability at most one half; an unused direction contracts to zero in every arm. For a tile parallel to J that meets k nonbackground private blocks, the expected charge is at most k/2^(k−1) ≤ 1 (and zero if k=0). Each projected arm has the same required off-seam boundary, so its expected number of interior tiles is at least its own minimum. Consequently a minimum fill of cost at most L+2 contains **at most four** nonlocal tiles in directions outside J.

Call these tiles transverse. Each fixes its whole J-word, or seam position. Each meets the exterior, the complement of the arms, in **at least two** of its three points. In fact, if a coordinate line had two points inside the union in a direction outside J, the line would be contained in an arm. To see this, a private line whose other private blocks are all at their anchors stays in its own arm (unless it has an unused mismatch); otherwise it can enter the arms only where its varied coordinate equals the anchor. The rule for an unused direction is immediate.

## Two small exterior-line facts

Distinct coordinate lines meet in at most one point. Three distinct lines cannot meet pairwise at three distinct points: the three pair intersections would be pairwise at Hamming distance one, hence would all lie on a single coordinate line. In a single seam position, no one, two, or three truncated exterior portions can XOR to zero. For three lines such a cancellation would force each line to meet each of the others at a different exterior point.

If four truncated exterior portions XOR to zero, all exterior points have multiplicity two: a point of multiplicity four would leave every line's second exterior point without a possible partner. The intersection graph on the four lines now has minimum degree two and no triangle, so is a 4-cycle. Its four pair intersections form an axis-aligned rectangle. Indeed each varying coordinate must occur at least twice along this word cycle, and consecutive edges cannot be in the same direction. The four lines are therefore four of the six lines in a ternary 3×3 plane. Replacing those four by the other two preserves the binary boundary and strictly decreases cost, since the three parallel rows and the three parallel columns cover the same nine points.

## Remove every possible exterior component

Group nonlocal J-parallel tiles by their fixed word u on coordinates outside J. Each group is a fill in a seam copy, lying wholly outside the arms. Its boundary there is nonempty, since an empty group could simply be deleted in a minimum. Viewed as a set of binary pure seam tensors that boundary sums to zero, and so has at least three distinct points. Hence each used exterior tuple u belongs to the transverse exterior parity sets at **at least three different seam positions**.

If there are no nonlocal J-parallel tiles, the transverse exterior parity must vanish at each position. By the small-line facts it can do so with at most four tiles only by the four-to-two rectangle shortening, impossible in a minimum.

Otherwise, transverse tiles must occur at three or four seam positions. Write Q_s for the XOR of their exterior portions in seam position s, as a subset of the words on coordinates outside J.

* **Three positions.** All three Q_s coincide because any tuple present needs three occurrences. If one position has two transverse tiles, its XOR must equal the exterior portion of the single tile at another position. These cannot be three distinct private-space lines, by the small-line fact. If one coincides, the other would have empty exterior portion, also impossible. Hence there is exactly one transverse tile per position, on the same private-space line.
* **Four positions.** Exactly one tile occurs per position. If a private-space line repeats, a point in another exterior portion but outside the repeated portion could occur at most twice. Therefore every portion is contained in the repeated one, and having at least two points forces identical lines. If all four private-space lines differ, an exterior point appearing on one line must meet at least two of the other lines. Since each line has at least two such points and it can meet another line only once, this would require at least four other lines, not three. Again all four are identical.

In the surviving pattern the transverse tiles are copies of one private-space line C over a set S of three or four seam positions. Let e∈{2,3} be the number of exterior points of C. Each of the e fixed exterior tuples of C carries a seam fill with the same boundary S. Since a group could be optimized in isolation, all these fills have the same minimum cost c. Delete all |S| transverse tiles and the e seam fills, and insert a copy of any one of those seam fills at each of the 3−e interior points of C. This preserves the boundary, by the product identity

```
boundary(S copies of C) = S × C
                       = (S × exterior(C)) XOR (S × interior(C)).
```

It replaces |S|+e·c tiles by at most (3−e)·c, a strict shortening. This removes the last possible nonlocal minimum.

## Scope, geometry, and small exact control

The proof extends the projection window by a discrete plane trade, not by moving or removing the marked seam. Short cycles in the intersection graph are a genuine matrix–geometry dictionary: four columns of the exterior incidence matrix can cancel only on the coordinate rectangle, and the six columns of the (3\times3) plane form a concrete binary dependency. That square-coordinate mechanism does not identify the tournament metagraph with a Platonic solid. The [Platonic/interchange archive](https://github.com/eliottcassidy2000/math/commit/8f310e67456c0860da4036365dd0eb04fa032c12) suggested using a local interchange rather than a global geometric identification; the [Lonely Runner torus split](https://github.com/eliottcassidy2000/math/commit/df9939ac856487b9e515d765f5c1ffdc26bb3e5a) suggested looking for a rectangular obstruction after separating coordinates; and the [bipartite tournament skeleton](https://github.com/eliottcassidy2000/math/commit/f8deb48d22d6b9480a25441da36760c4fe4a0fb1) suggested passing to the short-cycle graph. These are inspirations, not equivalences or global descent.

For a finite sanity check, enumerate private-space line portions of size at least two. In the five layouts below the numbers of portions are 4,20,24,25,105 and the four-line zero XOR counts are 1,2,3,1,3, all rectangle trades. The proof above, not the census, covers higher ranks. The first genuinely open charge window is L+3.

```js
function test(privateSizes,unused=0){
 const n=privateSizes.reduce((x,y)=>x+y,unused), d=Array.from({length:3**n},(_,i)=>Array.from({length:n},(_,j)=>Math.floor(i/3**j)%3));
 function outside(w){let z=0,h=0;for(const k of privateSizes){if(w.slice(z,z+k).some(Boolean))h++;z+=k;}return h>=2||w.slice(z).some(Boolean);}
 const ext=d.map(w=>outside(w));const E=[];
 for(let i=0;i<d.length;i++)for(let j=0;j<n;j++)if(!d[i][j]){
   const a=[i,i+3**j,i+2*3**j],b=a.filter(v=>ext[v]);if(b.length>=2)E.push({i,j,m:b.reduce((z,v)=>z^(1n<<BigInt(v)),0n)});
 }
 const p=new Map(E.map((x,i)=>[x.m,i])), Q=new Map(), count=new Set();
 if(p.size!==E.length)throw Error("two-line dependency");
 for(let a=0;a<E.length;a++)for(let b=a+1;b<E.length;b++){
   const k=E[a].m^E[b].m;
   if(p.has(k))throw Error("three-line dependency");
   for(const [c,d]of Q.get(k)??[]){
      const set=[a,b,c,d].sort((x,y)=>x-y);
      if(new Set(set).size!==4)throw Error("overlap");
      const L=set.map(i=>E[i]), axes=[...new Set(L.map(x=>x.j))];
      if(axes.length!==2||!L.every(x=>axes.filter(j=>x.j===j).length===1)||
         !dummystraight(L,axes,n))throw Error("not rectangle");
      count.add(set.join(","));
   }
   if(!Q.has(k))Q.set(k,[]);Q.get(k).push([a,b]);
 }
 return [E.length,count.size];
}
function dummystraight(L,axes,n){
 const digit=(x,j)=>Math.floor(x/3**j)%3;
 return L.every(x=>L.every(y=>Array.from({length:n},(_,j)=>j)
  .filter(j=>!axes.includes(j)).every(j=>digit(x.i,j)===digit(y.i,j))))&&
  axes.every(j=>L.filter(x=>x.j===j).length===2);
}
const r=[[test([1,1]),test([1,2]),test([1,1,1])],[test([1,1],1),test([1,1,1],1)]];
if(JSON.stringify(r)!==JSON.stringify([[[4,1],[20,2],[24,3]],[[25,1],[105,3]]]))throw Error("census");
```

## The next window: a nonlocal minimum at L+3 needs a seam-parallel excursion

An [independent proof of the L+2 cutoff](https://github.com/eliottcassidy2000/math/commit/d48999f60c45a03777061db64640e0fed03561e1) appeared alongside this argument. There is a further restriction one step later: **if the minimum is at most L+3 and there is a nonlocal minimum, it uses a nonlocal J-parallel tile.** In particular, a closed excursion confined to a single seam position cannot be the first failure of locality.

Indeed the charge budget now permits at most six transverse tiles. If there are no exterior J-parallel tiles, work in a seam position containing nonlocal tiles. All exterior point degrees there are even. An exterior point of multiplicity at least four is impossible: choose four lines through it. Each needs at least one additional exterior point cancelled, with no other line through the common point able to supply that cancellation. Any line not through the common point can hit at most one of the four away from that point. Two points in different directions from the common point differ in two coordinates and cannot lie on one coordinate line. With at most six lines total, there are too few such partners.

Thus the exterior point degrees are two, and every line has intersection degree at least two. A triangle is impossible; a 4-cycle gives the same shortening trade as above, regardless of other intersections. A 5-cycle is also impossible: the cycle in the word grid would use each of its directions at least twice and no two successive directions could coincide. With five steps that would require multiplicities 3 and 2, which cannot alternate cyclically. With at most six vertices, the intersection graph must therefore be a single 6-cycle, and each of its lines has exactly two exterior points.

But a line with exactly two exterior points varies between the two nonbackground symbols, so both exterior points have identical nonbackground coordinate support. The entire 6-cycle has the same support. In that support there are at most two directions in which changing a nonbackground coordinate to its background value enters the union of arms: with an unused nonbackground coordinate, only that coordinate can work; otherwise exactly two private blocks must be occupied, and a qualifying coordinate must be the sole occupied coordinate in one of them. So the exterior cycle lies in a product of at most two **binary** coordinates, with at most four possible points. It cannot be a 6-cycle.

The remaining L+3 problem genuinely couples different seam positions. The argument does not settle it. For the Pascal comparison board, the subsequent [top-block retraction theorem](https://github.com/eliottcassidy2000/math/commit/318547e18feb09205f1be1b4d51f98f6244d9934) transfers all these pure-block conclusions to top-block boundaries there: the separate issue of lower-row excursions has been ruled out by that retraction.
