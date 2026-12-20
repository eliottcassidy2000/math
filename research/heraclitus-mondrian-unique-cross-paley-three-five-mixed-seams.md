# A unique Mondrian seam and four missing tournament bits

These are independent extensions of [Euclid's split torus](https://github.com/eliottcassidy2000/math/blob/636032d3d484df711e71750641b3d38fc8667c73/research/euclid-riesel-mondrian-split-torus-knot-elliptic-tournament.md) and [Neményi's 39/40 (8\times5) Riesel obstruction](https://github.com/eliottcassidy2000/math/blob/1b63768d4d188932cd37c175c915e4ba0f544272/research/nemenyi-riesel-torus-knot-three-to-five-clock.md). One is a uniqueness calculation on a physical seam; the other counts completions of two coarse observations. Neither is a new global Mondrian or Riesel minimum.

## 1. Exactly one of the 32 fillings produces a four-way junction

Hold the [17 fixed rectangles in the source frame](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/inset25.csv#L1-L18) fixed. Take the [24-rectangle seed](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/solution24.csv), with all eight dihedral orientations, and insert its one equal-area strip on each of the four sides, then fit the 25 cells into the pinned opening. The strip must take 1/25 of the filling, and the seed is stretched to the other 24/25. This gives 32 named trials, with the frame and its orientation held fixed.

**All 32 trials have 42 noncongruent equal-area rectangles. Exactly one has an interior point of four-way contact:** the published solution, meeting tiles 12, 13, 35, 39 in that trial's ordering. The frame mark is 1/5 of the opening width, and the winning seed mark is 5/24; multiplication by 24/25 sends one to the other. This agrees with the [published pinned generator and proof](https://github.com/FreemanSlaughter/perfect-mondrian/blob/474bbbab78bb62546f3905c483e91a5e4a085661/four-way-junction/README.md), and rules out every alternative orientation and strip placement in that specific template. In contrast, the [126-piece hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/blob/474bbbab78bb62546f3905c483e91a5e4a085661/hexagon/README.md) calls for three disjoint shape inventories, not just a shared boundary cut. Its orientation projections and this pinned coincidence are different conditions.

The verification below uses the two source CSVs, not the published output. Coordinates are integers on one enlarged square. Interiors and area are preserved by the construction, since the seed fills its scaled region, the strip fills the complement, and the frame is fixed. The corner scan detects all four-way points: convex axis-aligned rectangles meeting in four quadrants must each have a corner there.

```js
// node seam.mjs solution24.csv inset25.csv
import {readFileSync} from 'node:fs';
const parse = file => readFileSync(file,'utf8').trim().split(/\r?\n/)
  .slice(1).map(l => l.split(',').slice(1).map(BigInt));
const C=4435200n,S=20055974400n,K=25n*C;
const [L,B,R,T]=[1570533888n,0n,18261078528n,14345237500n];
const base=parse(process.argv[2]);
const frame=parse(process.argv[3]).slice(0,17).map(t=>t.map(v=>K*v));
const rot=([x,y,w,h],n)=>[n-y-h,x,h,w];
const mirror=([x,y,w,h])=>[C-x-w,y,w,h];
let seen=0,crosses=[];
for(let f=0;f<2;f++){
 let q=base.map(a=>f?mirror(a):a);
 for(let r=0;r<4;r++){
  let v=[...q.map(([x,y,w,h])=>[24n*x,25n*y,24n*w,25n*h]),[24n*C,0n,C,K]];
  for(let b=0;b<4;b++){
   const tiles=[...frame,...v.map(([x,y,w,h])=>[
      L*K+(R-L)*x,B*K+(T-B)*y,(R-L)*w,(T-B)*h])];
   const shapes=new Set(),corners=new Map();
   tiles.forEach(([x,y,w,h],i)=>{
    shapes.add(w<h?`${w}/${h}`:`${h}/${w}`);
    if(42n*w*h!==(S*K)**2n)throw Error("area");
    [[x,y],[x+w,y],[x,y+h],[x+w,y+h]].forEach(([a,c],j)=>{
      if(a===0n||c===0n||a===S*K||c===S*K)return;
      const k=`${a}:${c}`;
      if(!corners.has(k))corners.set(k,[]);
      corners.get(k).push([i+1,j]);
    });
   });
   if(shapes.size!==42)throw Error("repeated shape");
   for(const values of corners.values())
     if(new Set(values.map(a=>a[1])).size===4)
       crosses.push([f,r,b,values.map(a=>a[0])]);
   seen++;v=v.map(a=>rot(a,K));
  }
  q=q.map(a=>rot(a,C));
 }
}
if(seen!==32||JSON.stringify(crosses)!=="[[0,1,0,[12,13,35,39]]]")throw Error("census");
console.log(seen,crosses);
```

## 2. On the 3×5 torus, even all the triangle and pentagon fibers leave four mixed bits

A second tournament on Euclid's same CRT grid comes from quadratic residues mod 31. Orient (x\to y) iff (y-x) is a nonzero square. On the 15-element multiplicative square subgroup label vertex (i) by (9^i); 9 has order 15. The forward differences mod 15 are `{1,2,4,6,7,10,12}`, by checking whether (9^k-1) is a square. Under `i ↦ (i mod 3,i mod 5)`, one coordinate fiber has differences `{10}` (order-three directed triangle), and the other has `{6,12}` (regular five-vertex tournament). Knowing **all** those named restrictions fixes three direction bits. There remain exactly four independent choices, the four sign-pairs of differences that change both coordinates. Thus the two readouts have **16** inequivalent completions among translation-invariant tournaments with the named fibers. In fact any isomorphism preserving both fiber partitions factors into two coordinate permutations. Each restricted tournament has only cyclic rotations (in the five-vertex case fixing a vertex fixes the ordered pair of its outneighbors and the ordered pair of its inneighbors). The coordinate translations fix all four mixed bits. This also shows that every completion has the same automorphism group (C_{15}) when the two partitions are retained.

The two partition topologies, consisting of unions of fibers, are incomparable. Their common refinement is discrete because two coordinate values name a point. Their common coarsening is indiscrete because independent changes of a coordinate connect any pair. Even the discrete common refinement cannot restore missing arcs: without the partitions its homeomorphism group is (S_{15}), and with the unordered cells of both named partitions it is (S_3\times S_5). Arcs reduce this to (C_{15}). These are forgetful maps on structures, not stages of a single automorphism tower. There is also a hard stop on transporting Platonic rotation symmetry into an ordinary tournament: an involution of a finite tournament is necessarily trivial, since a moved pair in a 2-cycle would reverse its connecting arc. The nonabelian simple dodecahedral rotation group (A_5) therefore acts trivially on any ordinary tournament, even if it acts faithfully on the undirected Petersen map or dodecahedron. No such restriction applies to the odd marked torus group. The trefoil's order-(2,3,5) spherical triangle quotient is another occurrence of this (A_5), not an alternate presentation of the cyclic torus register.

## 3. The order-five clock can be visible to divisibility and invisible to elliptic point counts

The original six Riesel guards all have orders dividing 24. On a lift to 120, every mod-5 fiber contains each mod-24 phase once, so every old guard pattern has the same frequency in each mod-5 fiber. A prime-31 guard has order of 2 exactly five and marks one new coordinate value, when chosen to be active. In the (8\times 5) problem its single label is only one of the admissible guards; it does not repair Neményi's extremal one-hole obstruction by itself.

Over (\mathbb F_{31}) the same generator (2) induces a five-cycle on the family (E_b:y^2=x^3+b) by (b\mapsto 2^3b). But ((x,y)\mapsto(2x,16y)) gives an actual curve isomorphism (E_b\simeq E_{8b}), because (16^2=8\bmod31). For (b=1) all five curves in the orbit have exactly 36 points, by counting square and zero values of (x^3+b) and adding infinity; the trace is −4 throughout. The same symmetry that moves a named prime-31 guard leaves the whole local Euler factor constant when it acts on these coefficients. This is finite-field isomorphism, not a statement about rank over the rationals.

## 4. The right curvature comparison

At a regular vertex the sign is the sign of (1/r+1/s-1/2) for faces of size (r) and vertex degree (s). The flat plane cases are (3,6), (4,4), (6,3); the trivalent spherical cases (3,3), (4,3), (5,3) give tetrahedral, cubic and dodecahedral maps. The Petersen graph realizes the cubic diameter-two Moore bound with girth five; it is the projective antipodal dodecahedral map, with six pentagons. The odd cycles are degree-two Moore graphs at their respective diameters; (C_5), not (C_3), is Petersen's degree-two comparator at fixed diameter two. In a closed trivalent map `Σ(6−r) f_r = 6χ` by counting edges and Euler characteristic: a sphere has defect budget 12, the projective plane 6, a torus zero. The flat split torus of Euclid and the Petersen map therefore differ by an exact curvature budget. The local 4-contact in the rectangular certificate is a separate coincidence and does not supply curvature or change a Riesel guard.

Primary references: [Zaslavsky, Petersen embeddings](https://people.math.binghamton.edu/zaslav/Tpapers/petersen.pdf#page=40) and [Planat et al., Brieskorn and torus-knot models](https://www.mdpi.com/2073-8994/10/12/773). For prior projective tests, see the [Petersen face-pool note](https://github.com/eliottcassidy2000/abstract-structures/blob/f9047cf115b2de83dbcdd5abe417ce9707a18dd1/abstract-concepts/petersen-hemi-dodecahedron-seven-face-pools.md).
