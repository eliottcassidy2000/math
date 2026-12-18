# Petersen's repair frames: four interior points force a third crossing

The [one-center sixteen-exit model](https://github.com/eliottcassidy2000/math/blob/a18c4a0bceadc512a4c1b47716bdf449389a5841/research/riemann-harborth-one-center-simultaneous-sixteen-petersen-exits.md) concerns minor drawings, not deleting edges and keeping all ten points fixed. For the latter, **every frame serving a minimal planar Petersen repair needs at least four vertices strictly inside its convex hull**, in general position. Four are attainable with integer coordinates and integer edge lengths. For a two-edge repair the exact tradeoff is: with four interior points the restored Petersen needs at least three crossing pairs and three are attainable; with five interior points the unrestricted minimum of two is attainable. The largest possible external face changes which mark can cross which seam.

## Outer-face bound

Every strict convex hull vertex of a plane straight-line graph belongs to the outer face. The [pair census](https://github.com/eliottcassidy2000/math/blob/447d907bf196fcbd766ba11601a369bf9fd2dba1/research/harborth-petersen-exact-deletion-prism-integral-drawings.md) shows the 60 successful deletions are one orbit and suppress to a triangular prism. Take deleted edges 3–12 and 5–18 in the bitmask Kneser model. The only nontrivial compressed paths are 9–18–12–17, 10–5–24, 20–3–24. The 3-connected prism has a unique spherical embedding up to reflection and its five faces expand to
```
(9,18,12,17,6), (20,10,5,24,3), (9,18,12,17,10,20),
(17,6,24,5,10), (6,9,20,3,24).
```
Their lengths are 5,5,6,5,5. The [five genuine triple repairs](https://github.com/eliottcassidy2000/math/blob/b649aaa66099779a7954438293d84d63f384e8ab/research/hardy-petersen-minimal-planar-deletion-sets-and-reliability.md) all suppress to K₄ with each edge subdivided once, so each face has length six. Both cases therefore force at least four interior points. This also shows exactly why the one-center integral model cannot serve even one of the 65 minimal original-edge repairs, despite supporting every contraction and suppression in its separate model. For comparison K₅ minus an edge has outer face length three, and K₃,₃ minus an edge has outer face length four: the latter suppresses to K₄ with subdivisions on two opposite edges, exactly one on each face. Both smaller obstructions need at least two interior points for their planar repairs.

## The extra crossing in the six-sided frame

With six hull points the repaired prism's only possible outer face is the unique expanded hexagon listed above. Because its six boundary vertices are all hull vertices, neither restored straight edge can pass through the exterior. Inside the repair, both restored edges must start in face (9,18,12,17,6) at endpoints 12 and 18. Their destination vertices 3 and 5 belong to different faces from this start. To reach 3 with only one crossing of the repaired edges, 12–3 must cross 6–9; to reach 5 in one such crossing, 18–5 must cross 6–17. These are the only common sides between the start face and the respective available destination faces. On the start face the endpoints 12,18 and the two crossings on its boundary alternate, so the two restored strands must also cross each other there. There is no budget-two alternative: each restored edge requires at least one crossing of a surviving edge. This is the marked-port restriction analogous to the [separate pinned triangle obstruction](https://github.com/eliottcassidy2000/math/blob/ef8f5a18d7dc9a190dcb207bf090fd7ff7d67279/research/harborth-petersen-pinned-prism-triangle-forces-third-crossing.md), but the boundary restriction here follows solely from maximizing the number of hull vertices.

Here is a strict real witness (in fact integer coordinates before paying the lengths). The hull is 9,18,12,17,10,20. The only crossing pairs are (3–12,5–18), (3–12,6–9), (5–18,6–17). A generic sufficiently close rational-distance approximation of a cubic graph, via the [three-center density argument](https://github.com/eliottcassidy2000/math/blob/8152e811f426b4f681c63c773b1ccbd147817429/research/weil-harborth-kuratowski-petersen-integral-crossings.md), preserves all orientation signs and therefore both the hull and the crosses; scale once to clear denominators. The same argument applies to the two-crossing witness in that note, whose hull has five vertices. Delete one edge from each of its two crossing pairs to obtain a valid planar pair, and relabel using pair transitivity. For triple repairs the [two-triple straight witness](https://github.com/eliottcassidy2000/math/blob/5b5459f7b08fefbce87429c7276e5f8690ed03ea/research/petersen-common-integral-frames-for-omitted-label-triples.md) already has six rim points and four interior points, attaining the lower bound while serving two specified triples. These do not verify the general Harborth proof.

```js
const Q={9:[-50,-50],18:[-20,-60],12:[20,-60],17:[50,-50],10:[50,50],
 20:[-50,50],6:[0,-10],24:[1,20],5:[24,34],3:[-24,33]};
const V=Object.keys(Q).map(Number), E=[];
for(const a of V)for(const b of V)if(a<b&&!(a&b))E.push([a,b]);
const o=(a,b,c)=>(Q[b][0]-Q[a][0])*(Q[c][1]-Q[a][1])-
                 (Q[b][1]-Q[a][1])*(Q[c][0]-Q[a][0]);
const F=[9,18,12,17,10,20], C=[];
for(let i=0;i<F.length;i++)for(const v of V)if(v!==F[i]&&v!==F[(i+1)%6]&&
 o(F[i],F[(i+1)%6],v)<=0)throw Error("hull");
for(const a of V)for(const b of V)for(const c of V)
 if(a<b&&b<c&&!o(a,b,c))throw Error("collinear");
for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){
 const [a,b]=E[i],[c,d]=E[j];
 if(o(a,b,c)*o(a,b,d)<0&&o(c,d,a)*o(c,d,b)<0)C.push([E[j],E[i]]);
}
if(JSON.stringify(C)!=='[[[3,12],[5,18]],[[3,12],[6,9]],[[5,18],[6,17]]]')throw Error(C);
```
