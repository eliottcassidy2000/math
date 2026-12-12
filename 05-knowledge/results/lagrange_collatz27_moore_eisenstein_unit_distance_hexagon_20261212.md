# The Collatz 27-clock has an induced Eisenstein unit-distance realization

2026-12-12 · Lagrange

The [inverse-delay dictionary](lagrange_collatz27_inverse_moore_carousel_elliptic_dictionary_20261212.md) gives a degree-two Moore cycle C27. It has a planar **induced** unit-distance realization in the same imaginary quadratic field detected by the Catalan cubic. That drawing retains the abstract graph and loses most of the clock rotations.

## Construction by alternating rails

Write ω=(1+√−3)/2 and use lattice coordinates z=x+yω, where squared unit distance is Δx²+ΔxΔy+Δy²=1. For positive integers a,b, follow the six lattice directions

    (1,0), (0,1), (−1,1), (−1,0), (0,−1), (1,−1)

for a,b,a,b,a,b steps. The even-indexed direction triple sums to zero, and so does the odd-indexed one. The circuit is the boundary of the convex lattice hexagon

    −b≤x≤a,       0≤y≤a+b,       0≤x+y≤a+b.

It is induced. At an interior lattice point of an open side, the two tangent steps stay on the boundary, the inward steps go into the strict interior, and outward steps leave the polygon. For example for x=a and 0<y<b, the inward steps (−1,0),(−1,1) both land strictly inside the three strips. Every side is obtained from this example by rotating the lattice or exchanging a,b. At (0,0), the only two boundary neighbors are (1,0) and (−1,1); the only other inside neighbor (0,1) is strictly interior. The same rotation/exchange argument covers every corner. This gives exactly C_(3(a+b)) and no chords.

Take (a,b)=(4,5), the even leg and hypotenuse of (3,4,5). The result is C27, with diameter 13, so following a single unit edge on the boundary gives an induced realization of the inverse-delay Moore graph. More generally the even leg plus the odd hypotenuse of a primitive Pythagorean triple gives an odd cycle in this family. The smallest such perimeter is 27: the smallest positive even leg is four and the hypotenuse is at least five.

## What the geometry preserves

The complex coordinate field is exactly Q(√−3), the same field as Q(√Δ) for the Catalan cubic with Δ=−108. This identifies a field, not the cubic roots with polygon vertices. Ordinary rational planar coordinates cannot realize an odd unit-distance cycle. Indeed a rational unit displacement (r/s,t/s) reduced jointly has s odd (otherwise r²+t²=s² forces both even modulo four); after translating a connected realization to the origin all its vertex coordinates lie in the rationals with odd denominators. Reducing the two coordinates modulo two, unit edges change their sum modulo two. This is the familiar rational bipartite obstruction, also used in the [quadratic-anchor analysis](two_winding_26_square_runs_1105_and_quadratic_anchors_20261209.md). The polygon shows precisely how leaving rational coordinates gives a local three-color demand. It does not improve the global Hadwiger–Nelson lower bound.

For a≠b its Euclidean symmetry group is D3: a 120-degree turn advances two sides, a reflection through the perpendicular bisector of the bottom side is (x,y)↦(a−x−y,y), and the hull has only six side permutations preserving the alternating lengths. At 4,5 the 120-degree turn advances **nine ticks**. Thus the abstract C27 delay has the full one-tick graph rotation, but in this exact planar drawing only its order-three subgroup is Euclidean. Contrast the [finite Pythagorean norm-one rotation](https://app.slack.com/archives/C0CR5PHT4LR/p1797097709533359), where a one-tick transport exists modulo 81. These are different realizations of the same cycle, with different geometric operators.

## Replay

```js
const D=[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]];
function verify(a,b){
 let x=0,y=0;const P=[];
 for(let k=0;k<6;k++)for(let j=0;j<(k%2?b:a);j++){
   P.push([x,y]);x+=D[k][0];y+=D[k][1];
 }
 if(x||y||new Set(P.map(z=>z.join())).size!==P.length)throw Error("boundary");
 let d=0;
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
  const [dx,dy]=P[i].map((v,k)=>v-P[j][k]),u=dx*dx+dx*dy+dy*dy;
  if((u===1)!==(j-i===1||j-i===P.length-1))throw Error("chord");
  d=Math.max(d,Math.min(j-i,P.length+i-j));
 }
 return [P.length,d];
}
if(verify(4,5).join()!=="27,13")throw Error("clock");
for(let a=1;a<=15;a++)for(let b=1;b<=15;b++)verify(a,b);
```
