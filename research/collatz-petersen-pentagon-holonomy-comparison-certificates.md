# Pentagon checks for the Collatz comparison tournament: six suffice, distance four

The [bulk descent receipts](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_bulk_descent_receipts_square_spine_height_code_20261209.md) allow a seed to be certified by a smaller source with the same future, even when the seed grows throughout the receipt. The [tournament of viewpoints](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_joint_viewpoint_tournament_receipts_20261209.md) says how to check that all named comparisons glue, including exact parity, integrality and positivity. The [one-eighth wedge](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) supplies a physical chord address for each comparison, not an automatic witness. Here is a sparse comparison stencil that exploits the degree-two to degree-three Moore transition.

A marked comparison edge carries the invertible positive affine map L=F_v^{-1}F_u on rational seeds. Each F is the exact affine map of one shortcut word. Keep the word guards separately. Compare the maps as functions, not solely at one seed or modulo a wheel. An oriented traversal against an edge uses its inverse. Normalize nine spanning-tree edges of the Petersen graph to identity by a change of coordinates at each vertex (each change is a positive affine map). There remain six variable edge maps, one per non-tree edge. A closed-walk check is whether its composed map is the identity.

## The exact pentagon test

The degree-two diameter-two Moore graph C5 has one cycle coordinate and one test. The Petersen graph is the degree-three diameter-two Moore graph. It has ten vertices and fifteen edges, hence six independent cycle coordinates. It has no triangles, but its twelve pentagons suffice. More precisely, exactly **494 of the 924** six-pentagon banks force all closed walks to have identity holonomy in the positive affine group. No five suffice. Any nine of the twelve suffice; eight can fail. A non-flat marking fails at least four pentagon tests, and four is attainable. These are identity tests of exact maps; if the only reports are one-bit pass/fail tests, a distance of four allows distinguishing a flat marking from a non-flat marking with one arbitrary wrong bit.

**Proof.** Let R be the integral signed incidence matrix of the twelve pentagons on the six non-tree edges. For an indicated collection of tests, first take log of each affine slope. Identity on all checked pentagons gives R_sub log(s)=0. If this matrix has rank six, all six slopes are one, so the maps are translations; now all checked identities give R_sub t=0, forcing the translations to vanish. Conversely, a rank defect gives a nonzero rational kernel, scalable to an integer kernel; use those coordinates as translations. This gives a counterexample in the affine chart, not a claim that all such arbitrary marks are supplied by legal Collatz word comparisons. In a complete comparison graph one can use the triangles through a fixed root instead: a star spanning tree leaves one chord map per such triangle. In the sparse Petersen graph triangle-only tests see nothing, but pentagons see the entire affine obstruction.

The determinant distribution of the 924 banks is 430 zero, 492 absolute determinant one, and two absolute determinant two. The latter two are still sufficient: genuine positive affine maps do not have an invisible sign phase. As a comparison, over additive mod 2 marks each exceptional bank loses one dimension. Thus the move from XOR to signed, positive affine comparison data changes which pentagon sets can verify the whole stencil.

After normalizing the tree, the choice of all twelve tests fails in at least four entries for any non-flat marking: deleting any three rows leaves rank six, as verified below. Equality also has a simple witness: keep every edge identity except one translation. Each Petersen edge belongs to four pentagons, and those four checks fail. The replay counts fifteen rank-deficient complementary four-deletion sets (one per edge).

## What it certifies

If a Petersen comparison stencil passes, all edge maps are compatible as functions of one root. The older compiler still must intersect the actual word guards with integrality, positivity and the inequality that some projected seed is smaller than the root. A full affine identity test is sufficient for the algebraic part of a whole arithmetic-family receipt; failure does not exclude a particular isolated root. Nothing here guarantees that a legal guarded witness with a smaller source exists for every seed. More tournament vertices alone do not supply that missing coverage.

## Replay

The edges are the outer pentagon, the five spokes, and the inner pentagram. Using zero-based vertex labels, the chosen edges and ordered pentagons, together with the non-tree edge indices, are:
```js
const E=[[0,1],[0,5],[5,7],[1,2],[1,6],[6,8],[2,3],[2,7],[7,9],[3,4],[3,8],[5,8],[0,4],[4,9],[6,9]];
const off=[7,10,11,12,13,14];
const C=[[0,1,2,3,4],[0,1,2,7,5],[0,1,6,8,5],[0,1,6,9,4],[0,4,3,8,5],[0,4,9,7,5],[1,2,3,8,6],[1,2,7,9,6],[2,3,4,9,7],[2,3,8,5,7],[3,4,9,6,8],[5,7,9,6,8]];
const R=C.map(w=>off.map(i=>{
 const [a,b]=E[i],A=w.indexOf(a),B=w.indexOf(b);
 return A>=0&&w[(A+1)%5]===b?1:B>=0&&w[(B+1)%5]===a?-1:0;
}));
const det=A=>A.length===1?A[0][0]:A[0].reduce((s,a,i)=>
 s+(-1)**i*a*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);
const good=[],hist={};
for(let m=0;m<4096;m++){
 const rows=R.filter((_,i)=>m>>i&1);
 if(rows.length!==6)continue;
 const a=Math.abs(det(rows));hist[a]=(hist[a]||0)+1;
 if(a)good.push(m);
}
if(hist[0]!==430||hist[1]!==492||hist[2]!==2)throw Error("bases");
let min=Infinity,ways=0;
for(let m=0;m<4096;m++)if(good.every(g=>g&m)){
 const k=m.toString(2).replaceAll("0","").length;
 if(k<min){min=k;ways=0;}if(k===min)ways++;
}
if(min!==4||ways!==15)throw Error("erasure law");
```
