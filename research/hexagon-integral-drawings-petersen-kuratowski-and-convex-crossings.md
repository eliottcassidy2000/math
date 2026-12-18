# Integer lengths are not the obstruction: Petersen and its two Kuratowski exits

Shiva Kintali's [new Hexagon preprint](https://hexagonmath.org/2612.03660v1) claims that every planar graph has a crossing-free straight-line drawing with integer coordinates and integer edge lengths. Its [disk extension reduction](https://hexagonmath.org/pdf/2612.03660v1#page=2) chooses the pentagonal boundary as part of the construction, rather than finding a point that pays five distances to a fixed pentagon. The results below are independently checkable special cases and controls, not an audit of the general proof.

The [marked Petersen atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md) warns against confusing operations on physical edges with operations on a derived graph. The [archived Kuratowski and flow comparison](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md) gives two literal exits: contracting all five spokes gives K5; deleting one vertex and suppressing its three old neighbors gives K3,3 with the three stretched paths forming a marked perfect matching. The former preserves cycle rank six; the latter leaves rank four. Neither operation is an isometry of integer-length drawings or a way of routing through an intersection.

## Which actual edge deletions make the three graphs plane-integral?

K5 and K3,3 each need exactly one deletion, and every edge is equivalent. Petersen needs two, but only **60 of the 105** pairs work. In the duad model P=KG(5,2), each edge joins disjoint two-subsets, so precisely one of the five underlying labels is omitted. Here is the exact rule:

| Two deleted edges of P | Number | What survives |
|---|---:|---|
| Share an endpoint | 30 | Nonplanar: contains P minus that vertex, a subdivision of K3,3 |
| Disjoint, same omitted label | 15 | Nonplanar: suppressing the four degree-two vertices gives K3,3 |
| Disjoint, different omitted labels | 60 | Planar: suppressing the four degree-two vertices gives the triangular prism |

The representative with first edge 12–34 has second edge 13–24 in the second row and 13–25 in the third row. To see that these exhaust the disjoint cases, fix 12–34. If the omitted label is again 5, the two other pair partitions of {1,2,3,4} are equivalent under its stabilizer. Otherwise the stabilizer is transitive on the four possible omitted labels; if the second omitted label is 4, the disjoint choices are 13–25 and 15–23, interchanged by swapping 1 and 2. The 30 incident pairs are ten vertices times three local edge pairs; the 15 equal-label pairs are five labels times three choices. Suppressing in the two representatives gives the claimed cores directly. For the prism, the triangles are (14,15,23) and (35,24,45), with matches in that order. For the nonplanar representative the two shores are {14,15,45} and {23,25,35}. A single edge deletion cannot suffice for Petersen, since the result contains P minus either endpoint.

The positive row has an explicit integral planar certificate. Put the outer prism triangle at (50,0), (−14,48), (−14,−48) and the inner triangle at half these coordinates. The outer sides are 80,80,96, the inner sides 40,40,48 and all three matching spokes have length 25. The nesting and matching rays give a plane drawing. Insert the marked degree-two vertices at equally spaced rational positions, and scale by six. For the representative deleting 12–34 and 13–25 the resulting coordinates are:
```
12 (54,−72)    13 (−42,0)    14 (300,0)     15 (−84,288)
23 (−84,−288)  24 (−42,144)  25 (172,96)    34 (44,192)
35 (150,0)     45 (−42,−144)
```
In particular every one of the 60 successful pairs, by relabeling, has a plane integral drawing without needing to assume the general preprint theorem.

The other two positive cases also have direct certificates. For K5 minus one edge, use common triangle A=(−24,0), B=(24,0), C=(0,32), and nonadjacent apices D=(0,18), E=(0,45). The outer triangle is ABE, C lies inside it, and D lies inside ABC; the three lengths from A or B to D,C,E are 30,40,51. For K3,3 minus one edge, suppress its two degree-two vertices to get K4, with two opposite edges to subdivide. Draw K4 with outer triangle (25,0),(−7,24),(−7,−24) and interior vertex (0,0), all six distances integral; scale by two for the midpoints of those two edges. Subdivision of already paid straight segments is unlike inserting a new vertex with three or more prescribed neighbors.

## Keeping every edge: exact convex crossing bills with integral lengths

Every finite graph admits a drawing on an integer-scaled circle with *all pairwise* distances integral, even if the graph is nonplanar. Use distinct rational unit complex numbers z_i in a short arc and place the vertices at z_i². Then
```
|z_i²−z_j²| = 2 |Im(z_i conj(z_j))|.
```
The right side is rational, and so are the coordinates. Rational points are dense on the unit circle by the elementary half-angle parametrization. We can impose any prescribed cyclic order and then clear all denominators. Thus integrality costs no additional crossings in a given cyclic order. One can choose generic points if avoiding triple crossings is desired; the count here is of pairs of crossing edges. Neither this construction nor the deletion certificates claim a fixed-boundary extension for the preprint.

The minimum numbers of crossing pairs with all vertices in convex position are **5 for K5, 3 for K3,3 and 9 for Petersen**. This is a convex constraint, not the unrestricted crossing number. K5 crosses once for each four-element subset. For K3,3 the 20 binary shore strings with three letters of each kind have crossing counts 3,5,9 with multiplicities 2,12,6. For Petersen an exhaustive cyclic-order scan has 181,440 labeled orders modulo rotation and reflection. Exactly 120 attain 9, all in one orbit of label permutations: the sample below has trivial dihedral stabilizer under Petersen automorphisms, and permutations of the five duad labels already give 120 distinct orders.
```
12, 13, 24, 35, 14, 25, 34, 15, 23, 45
```

There is also a short structural reason all the crossing counts in each of these three graphs are odd. Swapping adjacent positions occupied by u and v toggles the crossings for exactly
```
(deg(u)−ε)(deg(v)−ε) − |N(u) ∩ N(v)|,   ε = 1 if uv is an edge.
```
Each affected pair uses one edge from u and one from v, with distinct other endpoints; uv itself is a side of the polygon and never crosses. The expression is always even in these three graphs, by their adjacent/nonadjacent degree and common-neighbor counts. The same **order invariance of parity** holds for any odd-degree diameter-two Moore graph (the two common-neighbor counts are zero and one); the parity value for a different graph is not asserted here.

## Short replay for the convex part

```js
const P=[];
for(let i=1;i<=5;i++)for(let j=i+1;j<=5;j++)P.push(""+i+j);
const adj=(a,b)=>![...a].some(x=>b.includes(x));
function count(p,edge){
  let t=0,n=p.length;
  for(let i=0;i<n-3;i++)for(let j=i+1;j<n-2;j++)
    for(let k=j+1;k<n-1;k++)if(edge(p[i],p[k]))
      for(let l=k+1;l<n;l++)t+=+edge(p[j],p[l]);
  return t;
}
let hist={};
function go(a,left){
  if(!left.length){
    if(a[1]>a.at(-1))return;
    const c=count(a,adj);hist[c]=(hist[c]??0)+1;return;
  }
  for(let i=0;i<left.length;i++)
    go([...a,left[i]],[...left.slice(0,i),...left.slice(i+1)]);
}
go([P[0]],P.slice(1));
if(Math.min(...Object.keys(hist).map(Number))!==9||hist[9]!==120||
   Object.values(hist).reduce((a,b)=>a+b)!==181440)
  throw Error("Petersen histogram");
const w="12 13 24 35 14 25 34 15 23 45".split(" ");
let s=0;
for(let sign of [-1,1])for(let j=0;j<10;j++){
 const f=i=>(j+sign*i+10)%10;
 if(w.every((u,i)=>w.every((v,k)=>adj(u,v)===adj(w[f(i)],w[f(k)]))))s++;
}
if(s!==1)throw Error("order stabilizer");
```
