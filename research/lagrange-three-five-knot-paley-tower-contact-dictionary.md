# The 3→5 bridge: a new phase in the tower, a knot statistic of Frobenius, and lost tiling contacts

**Exact finite constructions.** Three operations that can look similar behave differently: extending a phase clock, evaluating an unmarked trace, and taking the reachability topology of a directed contact graph.

## 1. A pentagonal phase that really needs a larger Riesel clock

Use the [marked 509203 wheel](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/logarithmic_repairs_covers_20261116/CLOCKS.md), whose six labeled prime tests have exact joint period 24. In the [divergent automorphism tower](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf), Theorem 1 and Lemma 2 give the persistent product of affine factors on the four prime fields of order 3,5,7,11 after the first step. Doubling in the factor for 11 has order 10: its fifth power is negation, and its first and second powers are not the identity.

There is an actual extra Riesel mark in that factor, not just the same numeral: 509203 is 2 modulo 11, so 11 divides 509203·2^e−1 exactly when e is 9 modulo 10. Adjoining this seventh label raises the joint period to **120**, because preserving the 241-label requires a multiple of 24 and preserving the new label requires a multiple of 10. It does not alter the already proved composite cover. Each odd old phase has five lifts: exactly one lights the new label; an even old phase has none. Thus the new bit adds information unavailable from the 24-clock, but by itself does not name all five lifts.

This is also an exact root-of-unity comparison. The standard [Alexander formula for torus knots](https://homepages.math.uic.edu/~kauffman/KFI.pdf#page=52) gives the ordinary T(2,q) polynomial Φ_(2q)(t) for odd prime q. Its roots for q=3 already occur in the 24th roots of unity, while those for q=5 do not. The smallest root-of-unity clock containing both the old phase clock and the new knot roots is again 120. This is an equality of clocks, not an identification of the knot group with the Riesel cover. There is a separate topological bridge: [Milnor’s Brieskorn construction](https://www.jstor.org/stable/j.ctt1b7x7xd) gives the same spherical homology sphere Σ(2,3,5) as the five-fold cyclic branched cover of the trefoil or the three-fold cyclic branched cover of the cinquefoil. These are different marked covering descriptions of the same space.

## 2. The cinquefoil reads absolute Frobenius trace with one possible ambiguity

For an elliptic curve over an odd prime field, set a=p+1−#E(F_p), and write u,u^(-1) for the two normalized Frobenius roots, so x=u+u^(-1)=a/√p. Apply the symmetrized T(2,q) Alexander polynomial to t=u². The resulting value is (u^q+u^(-q))/(u+u^(-1)), with removable zeros evaluated as Laurent polynomials. For q=3 and 5 the values are
\[
 x^2-3,\qquad x^4-5x^2+5.
\]
Thus after clearing normalizations the trefoil and cinquefoil read a²−3p and **a⁴−5pa²+5p²**. The former always gives |a|. For the latter, equality between two different trace magnitudes occurs exactly when
\[
 a^2+b^2=5p.
\]
This follows by factoring the difference as (a²−b²)(a²+b²−5p). No such ambiguity is possible at p≡3 mod4: reduction modulo p forces both a and b to be zero modulo p because −1 is nonsquare, contradicting p²∤5p. In particular the cinquefoil statistic is injective on trace magnitudes in the [quadratic-residue Paley tournament regime](https://web.math.princeton.edu/~nalon/PDFS/paley.pdf). In the [archive’s marked split-cubic construction](https://github.com/eliottcassidy2000/math/blob/783b1fe87f1502c85cb994f2a676d93817eef205/research/lagrange-paley-elliptic-pencil-gram.md), the signed trace itself is the three-row Paley product sum. Dropping the orientation may lose its sign; the knot statistic never restores it.

Over F_13, the curves y²=x³+2x and y²=x³+6 have traces 4 and 7, respectively. Their distinct magnitudes collide at the cleared cinquefoil value **61**. At any odd p a collision has one even and one odd trace, because 5p is odd. A single extra bit, whether E has a rational nonzero point of order two, repairs the magnitude read: p+1 is even, so that bit is exactly the parity-of-a test by Cauchy’s theorem. Split cubics already have this bit fixed. No general sign recovery follows. These are local trace identities; neither the knot polynomial nor the reachability topology proves the [elliptic symmetric-power preprint’s](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/build/main.tex) global estimate.

## 3. Three- and five-fold rotations on the same Moore graph

Keep the [archive’s five cube labels on the dodecahedron](https://github.com/eliottcassidy2000/math/blob/783b1fe87f1502c85cb994f2a676d93817eef205/05-knowledge/results/riemann_three_to_five_moore_platonic_hodge_frames_20261210.md). Duads of labels are the ten Petersen vertices; disjoint duads share an edge. A 3-cycle on the labels has three length-three orbits and one fixed vertex (the pair of unused labels). Each length-three orbit is independent in the Petersen graph: a single internal edge would rotate into a forbidden triangle. A 5-cycle on the labels, in contrast, gives two actual induced pentagons, with disjointness steps ±2 on cyclic consecutive pairs and ±1 on cyclic nonconsecutive pairs. Thus a five-fold rotational orbit can be the degree-two diameter-two Moore graph C5 *inside* the degree-three diameter-two Petersen graph; a three-fold orbit cannot be an analogous face there. This is not the same classification as the flat triangular/square/hexagonal tilings and five Platonic solids: those come from the sign of 1/p+1/q−1/2 for the regular flags, as in the cited archive.

## 4. Discrete to indiscrete: exactly what tournament reachability drops

Declare a set open when it contains every vertex reachable from any vertex in the set. For a tournament this topology is the final-segment topology of the ordered list of strongly connected components, lifted to the original vertices. Consequently it is discrete only for the edgeless start of a filtration (for a full tournament with at least two vertices, at least one pair is comparable), and indiscrete for a strong tournament. If arcs are added in a filtration, the open-set families decrease. In a full tournament the component order is a total order; an automorphism of the topology fixes each component as a block and may permute arbitrarily inside it. In particular its group is the product of the symmetric groups of the component sizes. The actual tournament has an odd-order automorphism group: any nontrivial involution would exchange a pair and reverse the edge between them. So the coarser topology can add involutions not present before forgetting, and its automorphism group must not be substituted for that of the tournament in a tower.

The supplied tilings give a literal contact test:
- [Slaughter’s hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/hexagon/README.md) builds the 126-tile example in three 42-tile rhombi. The three **macro**-regions at the center have three cyclic interfaces; the two contact conventions (meeting at a point versus along a nonzero segment) give the same triangle there. This is about the rhombi, not a claim about the individual tiles at that point.
- The [four-way Mondrian certificate](https://github.com/FreemanSlaughter/perfect-mondrian/blob/main/four-way-junction/README.md), made from the [platers seed and frame](https://github.com/platers/mondrian-problem/tree/main/perfect), has the marked cyclic quadrants 12,13,35,39. Locally their segment-contact graph is C4, but contact at the junction point makes it K4 by adding the two opposite pairs. The matching cut is exactly (24/25)(5/24)=1/5. Keeping only reachability after orienting the cyclic seams makes the four vertices indistinguishable; it loses both the opposite-pair distinction and the metric equality that produced the crossing. More generally a d-sector fan changes C_d to K_d under that contact convention, adding d(d−3)/2 pairs; the first loss is at d=4. This is an incidence calculation, not a new minimum-tile theorem.

### Small integer controls

```js
const p=13,mod=x=>((x%p)+p)%p,S=new Set(Array.from({length:p},(_,i)=>i*i%p));
function tr(A,B){
 if(!mod(4*A*A*A+27*B*B))throw Error('singular');
 let a=0;for(let x=0;x<p;x++){const y=mod(x*x*x+A*x+B);a-=y===0?0:S.has(y)?1:-1;}
 return a;
}
const F=a=>a**4-5*p*a*a+5*p*p;
if([tr(2,0),tr(0,6),F(4),F(7)].join()!=='4,7,61,61')throw Error('knot');
const P=[3,5,7,13,17,241,11];
const bits=Array.from({length:120},(_,i)=>P.map(q=>{
 let t=1;for(let j=0;j<i;j++)t=2*t%q;
 return (509203*t-1)%q===0;
}));
if(bits.findIndex((_,d)=>d>0&&bits.every((x,i)=>x.join()===bits[(i+d)%120].join()))!==-1||
 bits.some((b,i)=>b[6]!== (i%10===9)))throw Error('clock');
```
