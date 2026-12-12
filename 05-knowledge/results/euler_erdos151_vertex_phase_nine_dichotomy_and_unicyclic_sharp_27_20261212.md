# Exactly 27 vertex phases for unbalanced ternary relation rings

[Shannon's 81-vertex board](https://github.com/eliottcassidy2000/math/blob/c4af9c5e972392734a48aed4699fb6f7ffc74f09/05-knowledge/results/shannon_erdos151_triangle_free_vertex_quotient_exact_27_phases_20261212.md) separates direction-marked phase colorings from selectors that see only the two quotient vertices. Here is an all-order **structural criterion for nine vertex phases**, and a **sharp 27-phase theorem** for every unbalanced connected ternary relation ring in the [unicyclic class](./euler_erdos151_ternary_degree_twenty_unicyclic_relation_closure_20261212.md).

A vertex-only selector at phase index 3^k consists of a linear quotient to F3^k and an ordinary triangle-free graph on those phase labels. Each projected original triangle must contain a selected target edge. We can remove any unused target edges. No step may map to zero, for its pure triangle would project to a single point.

## 1. An exact dichotomy on nine vertices

Let a quotient to F3² use nonzero image steps.

- If their image occupies at most three projective directions, a vertex-only selector exists. Choose a linear functional with kernel in a missing direction, and take one red pair of its three vertex classes. Every projected original triangle has all three residue values.
- If the image occupies all four projective directions and *no* mixed source plane has rank two in the projection, all projected triangles are pure affine lines. A triangle-free selector exists with the minimum 12 target edges, one for each line. For example, with a+3b coordinates take edges `01 03 04 15 18 23 24 28 35 47 57 78`. Each of the twelve affine lines contains a distinct edge and the displayed graph has no triangle, by direct inspection.
- If all four image directions occur and some mixed plane projects with rank two, no vertex-only selector exists. The three image directions of that plane make a K_(3,3,3). Every transversal triple of its parts is a projected triangle: the source plane maps bijectively to this nine-point plane, and all cosets carry the same shape. The fourth direction supplies the affine line in each part as a pure projected triangle. Thus any proposed red selector has a red edge in each part. Take their six endpoints. Every all-blue triangle there would have to be transversal (the within-part pairs are red), and transversal all-blue is forbidden. All-red triangles are forbidden by target triangle-freeness. This contradicts R(3,3)=6, which follows by taking three same-colored edges out of a vertex of K6.

In particular when the mixed-direction hypergraph is connected, the pure-only alternative with all four image directions is impossible: if every mixed triple has rank one then its directions all map to the same line, propagating throughout the component. Therefore on **every connected ternary direction system**, allowing nine vertex-only phases gives no more existence power than three. This structurally explains the negative side of the 81-vertex census, independent of how many admissible nine-phase kernels are tested.

(An ancillary exact census: the pure-only F3² case has 1926 labelled minimum selectors, in six affine orbits of sizes 54, 144, 432, 432, 432, 432. Choose one edge on each of twelve lines, prune any red triangle as choices accumulate, and partition by the 9*48 affine maps. This count is not needed for the criterion.)

## 2. The same 27-label target works for every unbalanced ring

Use the core shared directions e_i and leaves e_i+s_i e_(i+1) of the unicyclic theorem. Assume product s_i=−1. By changing representatives e_i and normalizing each leaf, put all minus signs on the closing seam: s_i=+1 except for the last. Let A,B,C be the coordinate axes of F3³. Map the first ℓ−2 shared directions to A, then the last two to B,C. This is a well-defined linear phase map since the shared directions form a basis. The image directions lie in `{A,B,C,A+B,B+C,C−A}`. The only non-pure image triples required are those of
`{A,B,A+B}, {B,C,B+C}, {C,A,C−A}`.
Every same-A step of the source circle projects to a pure triangle since A+A=−A is nonzero. At each tree attachment one new independent direction can be assigned the same image (with suitable sign) as the old direction; both new types and the old then project to a pure triangle. Thus the whole unicyclic system has these same requirements regardless of its length and attached trees.

The 27-label target below is triangle-free and covers all 54 required pure and 162 required mixed triangles. Extra phase-label triangles not lifted from the source are tested for *red triangle-freeness*, but need not be hit. The imbalance forbids a one-coordinate character by the [sign criterion](./euler_erdos151_unicyclic_exact_phase_and_weighted_spectrum_20261212.md), so Section 1 rules out index nine. The explicit target proves 27 is sharp. In the balanced case a one-coordinate bipartite target works and index three is sharp. The corresponding direction-marked costs are 9 and 3 respectively, so the separation persists at every allowable length, including with trees attached.

This is a statement about permitted compression of edge selectors, not a red-minimum claim or a solution of unrestricted #151.

### Fixed target and independent verification

Coordinates are a+3b+9c. The directions are encoded by their first-nonzero-1 representatives. The target has 74 red edges; list and replay:

```js
const W={"S":[1,3,9,4,12,19],"M":[[1,3,4],[3,9,12],[1,9,19]],"red":[[0,1],[0,2],[0,3],[0,6],[0,9],[0,18],[0,24],[1,4],[1,7],[1,10],[1,20],[2,5],[2,8],[2,11],[2,20],[2,26],[3,4],[3,7],[3,15],[3,21],[4,5],[4,8],[4,12],[4,13],[4,22],[5,6],[5,14],[5,17],[6,8],[6,15],[6,25],[7,16],[7,25],[7,26],[8,17],[8,23],[8,24],[9,11],[9,12],[9,15],[9,21],[10,11],[10,13],[10,18],[10,22],[11,14],[11,17],[11,19],[12,14],[12,16],[13,17],[13,21],[13,25],[14,15],[14,22],[14,23],[15,16],[15,24],[16,17],[16,19],[17,26],[18,19],[18,20],[19,22],[19,23],[19,25],[20,23],[20,25],[21,22],[21,23],[21,24],[22,26],[24,25],[24,26]]};

function replay(){
 const V=Array.from({length:27},(_,i)=>[i%3,i/3%3|0,i/9|0]),
 id=v=>v[0]+3*v[1]+9*v[2],neg=V.map(v=>id(v.map(x=>(3-x)%3))),
 norm=i=>V[i].find(x=>x)===2?neg[i]:i,
 d=(a,b)=>norm(id(V[a].map((x,i)=>(x+3-V[b][i])%3)));
 const key=t=>t.slice().sort((a,b)=>a-b).join(","),
 S=new Set(W.S),M=new Set(W.M.map(key)),R=new Set(W.red.map(q=>q.join(",")));
 let pure=0,mixed=0,all=0;
 for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)for(let c=b+1;c<27;c++){
  const dirs=[d(a,b),d(a,c),d(b,c)],s=R.has(a+","+b)+R.has(a+","+c)+R.has(b+","+c);
  if(s===3)throw Error("red triangle");
  if(dirs.every(x=>S.has(x)))all++;
  if(new Set(dirs).size===1&&S.has(dirs[0])){pure++;if(!s)throw Error("miss pure");}
  if(M.has(key(dirs))){mixed++;if(!s)throw Error("miss mixed");}
 }
 return {pure,mixed,all,red:W.red.length};
}
console.log(replay());
```
