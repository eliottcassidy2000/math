# Two marked-lift tests: a perfect hexagon and a trefoil twist

## A perfect hexagon has a distinct mate with the same three square projections

In [Slaughter's hexagon projection theorem](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/improvements/projection_bounds.md), a regular hexagon tiled by lattice parallelograms lifts to a stepped surface in a cube, with three square projections. The [126-piece example](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/README.md) uses three rhombi, each obtained from an integer Mondrian square with 42 tiles. There is an exact twofold ambiguity even if one keeps **all three coordinate-plane partitions**, not just their shape counts:

* Place the three square partitions on the three coordinate-zero faces of a cube.
* Alternatively translate each partition to the opposite parallel face, with no reflection or reorientation of its planar coordinates.
* Project along the cube diagonal. Each triple of faces tiles the same hexagon with three rhombi. The projected fine tiles are perfect for both, because their individual geometry only translates, and the shapes are disjoint across the three named charts.

The two outputs are not congruent under the hexagon's dihedral group. Every symmetry identifying them must preserve the three orientation families individually because the shape inventories distinguish the families. The only such symmetries of a regular hexagon are identity and half-turn. Identity does not move the rhombi to the opposite triple. A half-turn would require each original square chart to be invariant under central inversion after translation back. In a perfect chart every tile shape is unique, so inversion would fix every tile separately, making every tile center the square center. That is impossible for a nontrivial tiling. In the cube model, the missing discrete datum is *which corner of the cube the three faces meet at*.

### Exact 126-piece control

I read the [published integer vertices](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/side-1996131020083200/hexagon-126.csv). In its oblique coordinates the hexagon is |x|,|y|,|x+y|≤N, with N=1996131020083200. Sort tiles by the absent edge normal from the ordered list x,y,x+y. The three 42-tile classes translate by (0,−N), (N,0), and (−N,N), respectively. The translated certificate passes **all 7,875** pairwise separating-axis checks, uses the original equal area, and covers the same hexagon by area. Translation keeps every exact shape. This makes a second geometrically distinct 126-tile witness with identical normalized square charts, not a smaller tile count or an optimality claim.

```js
// csv is the contents of the linked 126-piece CSV.
const A=csv.trim().split('\n').slice(1).map(l=>l.split(',').slice(1).map(BigInt));
const P=A.map(x=>Array.from({length:4},(_,i)=>[x[2*i],x[2*i+1]]));
const U=[[1n,0n],[0n,1n],[1n,1n]],N=1996131020083200n;
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1];
const edge=(a,b)=>U.findIndex(u=>dot(a,u)===dot(b,u));
const G=U.map((u,i)=>P.filter(p=>![edge(p[0],p[1]),edge(p[1],p[2])].includes(i)));
if(String(G.map(g=>g.length))!=='42,42,42')throw Error('orientation');
const d=[[0n,-N],[N,0n],[-N,N]];
const Q=G.flatMap((g,i)=>g.map(p=>p.map(v=>v.map((x,j)=>x+d[i][j]))));
const mn=a=>a.reduce((x,y)=>x<y?x:y),mx=a=>a.reduce((x,y)=>x>y?x:y);
const span=(p,u)=>[mn(p.map(v=>dot(v,u))),mx(p.map(v=>dot(v,u)))];
const area=p=>{let s=0n;for(let i=0;i<4;i++){const [x,y]=p[i],[a,b]=p[(i+1)%4];s+=x*b-y*a;}return s<0n?-s:s;};
let pairs=0,total=0n;
for(let i=0;i<Q.length;i++){
 for(const u of U){const [a,b]=span(Q[i],u);if(a< -N||b>N)throw Error('outside');}
 if(area(Q[i])!==area(Q[0]))throw Error('equal area');
 total+=area(Q[i]);
 for(let j=0;j<i;j++){pairs++;if(!U.some(u=>{
  const [a,b]=span(Q[i],u),[c,d]=span(Q[j],u);return b<=c||d<=a;
 }))throw Error('overlap');}
}
if(pairs!==7875||total!==6n*N*N)throw Error('coverage');
```

There is a contrast at the local scale: a box flip using exactly one whole tile per face cannot preserve perfectness. For box sides a,b,c the three moving tile areas are proportional to ab,bc,ca, so equal area forces a=b=c, repeating the shapes. More generally for a box flip made of whole tiles, at most one face can be a singleton (two singleton faces with equal area share one side, hence repeat dimensions). Conditional on the [minimum 24 imported in the projection note](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/improvements/projection_bounds.md), any such flip with noncongruent equal-area tiles needs at least 1+24+24=49 moved tiles. This is a bound on the specified move, not a minimum for perfect hexagons.

The [four-way 42-tile certificate](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/four-way-junction/README.md) keeps a different mark: the actual seam **position**, not a corner orientation. The [platers 24-square](https://github.com/platers/mondrian-problem) has a core cut at 5/24; its one appended strip scales the core by 24/25 and makes that cut coincide with the outer cut 1/5. Abstract contact counts or the area multiset cannot by themselves certify this equality. This is complementary to the [archived diagonal seam projection](./mondrian-marked-seam-projected-height-count.md).

## The same knot and tournament tower can conceal a Frobenius sign

Use smooth members E_t: y²=x³+t of the cusp family over characteristic not 2 or 3. The singular member's link is the (2,3) torus knot; over an algebraic closure every nonzero member is isomorphic by scaling x,y by u²,u³ with u⁶ the parameter ratio. The singular link and geometric elliptic isomorphism type therefore do not specify the finite-field twist. The archive already associates [plane knots to branch charts](../05-knowledge/results/catalan_torus_knot_fixed_field_20261129/README.md) and recovers the [local trace from named tournament gates](../05-knowledge/results/tournament_dictionary_optimal_frobenius_trace_gate_pencil_20261211.md).

Here is a direct obstruction to forgetting the signs. Take p=7 and t=2 or 5=−2. Neither x³+t has a root. On the seven field vertices use the Paley tournament x→y if y−x is a nonzero square. Add an apex pointing to x precisely when χ(x³+t)=+1. The points with χ=−1 point to the apex. Under x→−x, because χ(−1)=−1, the board for −t is isomorphic to the **converse** of the board for t. This includes the apex arcs by χ((−x)³−t)=−χ(x³+t). Consequently both boards have the same numbers of Hamilton paths, identical characteristic polynomials and all adjacency power traces (converse transposes), and isomorphic ordinary automorphism towers (a permutation preserves all arrows iff it preserves their reversals). Their reachability Alexandrov topologies are both indiscrete: the Paley board contains the 7-cycle of successive +1 increments, and the apex has arrows both ways into it.

But a_7(E_2)=−1 and a_7(E_5)=+1, since the numbers of positive versus negative χ values are 4:3 and 3:4. Thus **even all of those unmarked invariants together do not determine the trace sign**. The single named comparison between apex and x=0 distinguishes the two. This shows exactly which information the local model loses. It does not imply a relationship between automorphism-tower divergence and the elliptic Riemann hypothesis.

## What 3→5 transfers to the Riesel wheel

For a regular map with face size p and vertex valence q, the inequality is (p−2)(q−2)<4 on the sphere and equality in the plane. The flat pairs are (1,4),(2,2),(4,1) in the shifted variables; the spherical pairs are (1,1),(1,2),(2,1),(1,3),(3,1). Duality swaps coordinates, so the planar duality types are a fixed point and one pair, while spherical types are a fixed point and two pairs. On Moore graphs the literal diameter-two step is C5→Petersen; the dodecahedron's antipodal quotient, not a match of dimensions, supplies the bridge. These facts are separated in [the prior 3→5 note](./moore-platonic-3-to-5-and-marked-pythagorean-ports.md).

The Riesel cover places its own exact constraint on reciprocal sums: with m(r) labels hitting an exponent slot,
```
fraction covered = sum_p 1/ord_p(2) − average_r (m(r)−1)_+ .
```
The first term is comparable to a local angle budget; the second is an additional overlap term absent from the regular-map divisor test. In the 24-wheel the first term is 4/3 and the overlap is 1/3, so the signed margin closes exactly. The [sharp four- and five-clock result](./gauss-riesel-obstinate-four-five-clock-frontiers.md) forces defects 1/16 and 1/32 even when all labels and periods are free; the sixth closes the wheel but does not describe a sixth Platonic solid or prove Riesel minimality. The [seven-moment hole](./gauss-riesel-wheel-seven-positive-frobenius-moment-controls.md) shows a second way of forgetting the register: positive low-degree moments cannot replace the marked slot condition. In all three geometric examples, it is the extra *named relation* rather than the coarse size that distinguishes the realizations.

## Reachability classes forget even the first automorphism-tower step

For a fixed Hamilton path the archive's [Alexandrov lattice](../05-knowledge/results/tournament-reachability-topology-complement-star-and-refinement-lifts.md) interpolates between the strongly connected/indiscrete board and the total-order topology. Discrete opens are available only *before* forcing reachability of every oriented edge; for n>1 they are not a topology in this particular lattice. Its indistinguishable blocks are the strong components, so topological automorphisms permute points freely inside each ordered block.

Here is a seven-vertex contrast in the indiscrete class. The transitive tournament with only the extremal arc reversed is strong; all score classes have size at most two. Its automorphism group is trivial because the group has odd order (an involution would swap the endpoints of an arc), but also embeds into a product of groups of order two. The Paley tournament on the same seven vertices has group C7⋊C3 of order 21. Translations and square multipliers yield the 21 automorphisms; a stabilizer of zero acts on its outgoing triangle and is determined there, because the three incoming vertices have distinct comparison profiles to that triangle. Hence there are no additional automorphisms.

The automorphism tower of the Paley board's group starts **21→42→42**, while the other starts **1→1**. To calculate the nontrivial case, an automorphism preserves the normal translation group C7 and is scalar there. It fixes the quotient C3 because distinct multipliers act distinctly on C7 and the multiplier group is abelian. A generator in the order-three complement may be translated arbitrarily, giving precisely 7·6 automorphisms, with the resulting group AGL1(7). Repeat the same calculation for the order-six complement to see that AGL1(7) has exactly 42 automorphisms. It is centerless, so all of them are inner and the tower stops. Both reachability topologies are indiscrete with topological group S7. Thus even specifying the topology *and* the number of vertices does not determine the tournament group or its tower. The larger divergent tower in [Divergence.pdf](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf) is an unrelated centerful construction; this example only separates observables.
