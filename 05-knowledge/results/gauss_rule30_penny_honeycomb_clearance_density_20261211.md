# The first-order clearance cost of the Rule 30 penny honeycomb

The [period-five live honeycomb](./fermat_rule30_live_honeycomb_period_five_20261211.md) has three sites and four contacts per translation cell, with one of the three honeycomb edge families subdivided. [Nemenyi's faithful penny lattice](./rule30_rational_penny_honeycomb_live_wave_20261211.md) used horizontal subdivision and reflected slants. Euclid independently obtained the universal density supremum by making those slants asymmetric. This note keeps the slants reflected and instead tilts the subdivided chain. It also gives a sharp first-order tradeoff between density and noncontact clearance in the full standard three-site translation presentation.

**Theorem.** For small η>0 require every nonedge to have distance at least 1+η, while contacts have length one. Let D(η) be the infimum cell area over translation-invariant realizations with the standard two-shift, three-site cell (both bent and straight subdivided chains allowed). Then
```
D(η) = 3√3/2 + (5/√3) η + O(η²).
```
The same infimum to this order is approachable by rational realizations. Hence maximum site density in this class is 2/√3 − 20η/(9√3) + O(η²). At clearance zero the universal packing supremum is approached but is not attained by a faithful realization. The positive-clearance lower coefficient is asserted for this fixed translation presentation, not arbitrary larger-period embeddings.

## Explicit tilted chain with symmetric slants

Let u=(c,e) and w_±=(−a,±b), with a,b,c,e>0, a²+b²=c²+e²=1. Take phases 0,u,2u with periods T_±=w_±−2u. Thus phase 0 touches phase 2 in the two shifted cells, and phases 0–1–2 have the prescribed consecutive contacts.

The geometry is clearest in columns. Within any given phase column, successive centers are spaced vertically by 2b. Horizontally the columns repeat gaps c,c,a. Across a gap of type c the nearest relative heights are e and e−2b, and across a gap of type a the nearest heights are b and −b. Thus if b>e, the first type gives one contact and its closest noncontact distance is sqrt(1+4b(b−e)); the second type gives precisely two contacts, with the next distance sqrt(1+8b²). Nonconsecutive columns have horizontal separation at least min(2c,a+c). These statements hold for both periodically recurring c gaps because the two phases differ by one copy of u. In particular near (b,e)=(1/2,1/2) only 2b and sqrt(1+4b(b−e)) limit the clearance.

Set b=(1+η)/2 and e=1/[2(1+η)]. Then both limiting noncontact distances are exactly 1+η, while more distant pairs stay separated by a fixed gap. The determinant is 2b(a+2c). At η=0 it is 3√3/2, and its derivative there is 5/√3. Taking a clearance slightly larger than η before making rational Pythagorean approximations gives rational realizations with the same first-order area (take extra clearance o(η²)). For example b=33/65, a=56/65, e=8/17, c=15/17 give exact area 3256044/1221025 and clearance at least 1122/1105, already denser than the original symmetric-horizontal family.

## Why the five missing contacts force the linear cost

Here is a self-contained density argument for periodic packings. On a sufficiently large flat torus of periods of the packing, add centers until no further point at distance at least one from every center can be added. Packing cardinality is bounded, so this terminates; the resulting covering radius is strictly less than one by compactness. Its periodic Delaunay triangulation (triangulate any cocircular faces) therefore has circumradii <1. A triangle of circumradius <1 and all sides ≥1 has largest angle in [π/3,2π/3): a larger angle leaves another angle ≤π/6, giving opposite side <1 by the sine rule. Its area is at least √3/4, by the two adjacent unit lower bounds and the sine of this angle. Equality forces an equilateral unit triangle. A toroidal triangulation has twice as many triangles as centers, giving area at least √3/2 per center. At equality no centers could have been added, and the triangulation is the unit triangular packing, which has extra contacts and is not faithful.

For an arbitrary sequence of almost-optimal standard three-site presentations at η→0, normalize the first site to zero. All three site positions and two periods are bounded: the subdivided chain has two unit vectors, and each period differs from its endpoint displacement by a unit direct edge. Their determinants stay at least 3√3/2, so we can pass to a nondegenerate limiting lattice and three distinct phase cosets. If the area fails to tend to 3√3/2, the asserted first-order lower bound holds along that subsequence automatically. Otherwise the equality case above makes this limit exactly triangular. Its Delaunay faces are strict empty circles, so in nearby periodic packings the combinatorics and their six triangles per cell persist. All four unit contacts belong to this triangulation (an open disk with a unit contact as diameter contains no other site, and in fact its boundary contains no third site either). There are nine Delaunay edges per cell by Euler. Therefore five edges have length at least 1+η.

At an equilateral unit triangle the derivative of area with respect to each side is 1/(2√3). If δ_e is the nonnegative excess of a nearby Delaunay edge over one, summing Taylor over the six faces thus gives
```
area = 3√3/2 + (1/√3) Σ_e δ_e + O(Σ_e δ_e²).
```
For packings competing with the explicit upper construction the area excess is O(η). As all δ_e tend to zero, the positive linear term forces Σ_e δ_e=O(η), and the quadratic error is O(η²). At least five of these excesses are ≥η, which gives the matching lower bound. Constants in this Taylor argument are uniform when lengths are close enough to one, independent of which triangular limit arose.

## Exact finite replay of the displayed rational packing

```js
const L=1105n,a=952n,b=561n,c=975n,e=520n;
if(a*a+b*b!==L*L||c*c+e*e!==L*L)throw Error("unit");
let tests=0, edges=0;
for(let i=-12;i<=12;i++)for(let j=-12;j<=12;j++)for(let r=-2;r<=2;r++){
 if(!i&&!j&&!r)continue;
 const z=BigInt(i+j), d=BigInt(i-j), q=BigInt(r);
 const x=-(a+2n*c)*z+c*q, y=b*d-2n*e*z+e*q;
 const dist=x*x+y*y;
 const wire=(!i&&!j&&Math.abs(r)===1)
   || (r===2&&((i===1&&!j)||(!i&&j===1)))
   || (r===-2&&((i===-1&&!j)||(!i&&j===-1)));
 if(dist<L*L||(dist===L*L)!==wire)throw Error("faithfulness");
 if(!wire&&dist<4n*b*b)throw Error("margin");
 tests++;edges+=Number(wire);
}
console.log({tests,edges,areaNum:String(2n*b*(a+2n*c)),areaDen:String(L*L)});
```
