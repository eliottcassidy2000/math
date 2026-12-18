# The Petersen switch census already covers all integer charges

For the unit-segment split network in the [three-switch energy census](https://github.com/eliottcassidy2000/math/blob/250ff38d420b72c36d1fa15190e5776f8dde8698/research/petersen-double-triple-switch-sharp-integer-energy-excess.md), the maximum integer-flow premium 1394/351 is not confined to three paired injections. **It is the sharp maximum for arbitrary integral net charges summing to zero on all 16 vertices.** The unrestricted continuous squared covering radius of the circulation lattice is instead **349/78**, higher by **353/702**. These distinguish the integral charge residues, all real phase shifts of the flow lattice, and the [geometric-length model](https://github.com/eliottcassidy2000/abstract-structures/blob/0f6c8dd3ac0b5e2ddde26b1051e2f050c0353434/abstract-concepts/integral-drawing-kuratowski-crossing-flow-resistance.md), which is not used here.

## Why the three switches exhaust the critical group

For an integral charge b of sum zero, its real minimizer is the gradient of a potential solving Lφ=b. The minimizer is integral iff φ can be chosen integral: in a connected graph, integral edge potential differences imply integral potentials after normalizing one vertex. Hence the charge classes modulo integral-optimum translations are exactly the graph critical group, the quotient by the image of the integer Laplacian. Its order is the spanning-tree count, or equivalently the determinant of an integral cycle Gram matrix (the fundamental-cycle maximal minors are ±1 precisely on complements of spanning trees and zero otherwise).

For the network at hand this determinant is 13,689, as the six-row matrix below verifies. The three-switch lattice of charges already has 13,689 distinct images: the cited exact carry test gives index 39·351. Thus it is onto. Every charge is congruent to one of the original switch triples. Translating by the real optimal gradient for that difference, which is integral by definition of the congruence, preserves the squared premium by orthogonality to circulations. The earlier exact max and its twelve maximizing critical classes therefore apply without restricting the charge support.

## A continuous bound from a weighted cube

Suppress the six subdividing vertices *for the circulation lattice only*. Each resulting edge weight w is its length in segments, so weights are 1 or 2. Equip real edge coordinates with inner product Σw_e x_e y_e, and let C be its circulation subspace. The Voronoi cell of the integer circulation lattice is the orthogonal projection onto C of the edge cube [−1/2,1/2]^E.

Indeed a projection of a cube point pairs with any integral circulation c by at most Σw_e |c_e|/2≤||c||²/2, which is the Voronoi inequality. Conversely for z in the Voronoi cell, the simple directed cycle inequalities say that the bidirected arcs of costs w_e/2∓w_e z_e have no negative directed cycle. A shortest-path potential added to the normalized edge coordinate as (φ_v−φ_u)/w_e moves z into the cube. The added vector is orthogonal to C, so z was a cube projection. This proof also explains why measuring whole integer charge classes is stronger than rounding unmarked coordinates independently.

The maximum squared norm on the projected cube is attained at a projected cube vertex. Let B be the six-row integral fundamental-cycle basis. For each of the 2^15 signs s, write y=B diag(w)s. The associated vertex candidate has squared norm yᵀG^(−1)y/4, with G=B diag(w)Bᵀ. The exact replay finds maximum numerator 244,998 against denominator 4·13,689, reducing to 349/78. In particular the continuous worst point is not attained by an integral charge in this graph.

```js
const W=[1,1,1,1,1,1,1,1,1,2,2,2,2,2,2];
// Edge order after collapsing the six degree-two pins:
// 09,19,26,28,35,37,49,58,67,08,15,16,24,07,34.
const B=[
 [0,0,1,-1,1,-1,0,1,1,0,0,0,0,0,0],
 [1,-1,0,0,0,0,0,1,0,-1,1,0,0,0,0],
 [1,-1,-1,1,0,0,0,0,0,-1,0,1,0,0,0],
 [-1,0,0,-1,0,0,1,0,0,1,0,0,1,0,0],
 [0,0,0,0,1,-1,0,1,0,-1,0,0,0,1,0],
 [-1,0,0,0,-1,0,1,-1,0,1,0,0,0,0,1]];
const G=B.map(x=>B.map(y=>W.reduce((s,w,i)=>s+w*x[i]*y[i],0)));
function det(A){
 if(!A.length)return 1;
 return A[0].reduce((z,x,j)=>z+(j%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
}
const D=det(G);
const U=G.map((g,i)=>g.map((_,j)=>((i+j)%2?-1:1)*
 det(G.filter((_,k)=>k!==j).map(r=>r.filter((_,k)=>k!==i)))));
let max=-1, S=new Set;
for(let m=0;m<(1<<15);m++){
 const t=B.map(r=>W.reduce((s,w,i)=>s+r[i]*w*(m>>i&1?1:-1),0));
 const v=t.reduce((z,a,i)=>z+a*U[i].reduce((s,x,j)=>s+x*t[j],0),0);
 if(v>max){max=v;S.clear()} if(v===max)S.add(t.join());
}
if(D!==13689||max!==244998||S.size!==120)throw Error([D,max,S.size]);
```
The six chord positions 8,10,11,12,13,14 in zero-based order give the identity submatrix in B; deleting those edges leaves the fundamendal tree, so there is no hidden change of circulation lattice. The [split-prime valuation width atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/60122467f8ab81c5bf0514157c01e9de1d52b0ac/abstract-concepts/split-prime-valuation-width-of-subset-rotation-banks.md) has a parallel distinction between all real or formal choices and the actually attainable integral marks, but does not identify the two lattice problems.
