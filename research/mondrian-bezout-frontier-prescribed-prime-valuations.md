# Prescribed local valuations change the least Mondrian gap

This addresses the valuation question raised after the [ordinary Bézout frontier](https://github.com/eliottcassidy2000/math/blob/5b3a40e9d875ff184d9f2b42f1525e885140024c/research/mondrian-24-affine-collision-walls-and-first-aspect-improvement.md). The shape objective is relative excess |x−y|/min(x,y), with a budget on ab and with a square excluded. Ignore the finitely many forbidden positive rational slopes b/a, none equal to the square slope. For the 24-piece Mondrian scaffold take x=672a,y=275b after common normalization; in general use x=Ua,y=Vb with positive coprime U,V.

For complementary independent derivations of the full gap spectrum, see [Euler’s CRT count](https://github.com/eliottcassidy2000/each-problem/blob/d6a61651a1d2e08641629a907259c24692fb2fdf/mondrian/exact-side-gap-with-prescribed-axis-valuations.md) and [Gauss’s aspect frontier](https://github.com/eliottcassidy2000/math/blob/8daec5fed0b6bccf93b2dcad66578829923b51a8/research/mondrian-prescribed-valuations-exact-gap-spectrum-and-frontier.md). The finite 51,040-budget example below is the additional point of this note. Physical side lengths and gaps are 24 times the normalized values.

## Exact smallest feasible gap and eventual optimality

Prescribe v_p(a)=u_p and v_p(b)=v_p at a finite set of primes. Put α_p=v_p(U)+u_p and β_p=v_p(V)+v_p. The least positive gap is

    δ = product p^(min(α_p,β_p)+ε_p),
    ε_p=1 if p=2 and α_p=β_p, otherwise 0.

In particular, unit gap need not survive, and the best relative aspect at a finite budget need not even use the *smallest feasible* gap. It eventually does.

Every gap is divisible by δ, by subtracting unequal-valuation numbers or by subtracting two odd units at the common binary valuation. For either sign solve Ua−Vb=±δ, which has an integral line of solutions because gcd(U,V)=1. To check that the valuation constraints leave a nonempty residue class of its parameter, first work at a single p. Write x=p^α X, y=p^β Y with X,Y required units. If α<β, pick Y a unit arbitrarily and solve X=(±δ/p^α)+p^(β−α)Y, which is automatically a unit. Use the symmetric argument if α>β. For α=β at odd p, select the residue of Y avoiding 0 and ∓δ/p^α; at p=2, every odd Y works since δ/p^α is even. The resulting x,y are divisible by the p-parts of U,V and yield local solutions for a,b. One can choose integer representatives for each coordinate modulo powers of p; since U or V is a p-unit, the original Bézout line realizes that compatible parameter class. CRT combines the local classes. Taking a large positive parameter avoids the finite walls because b/a tends to the unblocked square slope, and gives infinitely many legal pairs for either sign. The positive smaller side on each selected progression increases by a fixed step P.

For budget B on ab, put S=√(UVB). Along a δ-gap progression, the continuous best smaller side is (√(δ²+4UVB)−δ)/2≥S−δ/2. For sufficiently large B the progression supplies an integer value at most P below this bound. Once S>2P+δ and the progression is in the wall-free neighborhood, this value exceeds S/2. Its relative excess is then <2δ/S. Any other gap is at least 2δ, while its smaller side is ≤S; it cannot win. This is an effective eventual statement, not a claim that the gap test works unchanged at the first available budget.

## Binary example: 64, then 640, then back to 64

Require a odd and v₂(b)=5. Since v₂(672)=5 and v₂(275)=0, both side valuations equal 5, and the least nonsquare gap is 64. It first arrives at (a,b)=(13,32), budget 416. Nevertheless **(145,352) at budget 51040 is strictly better although its gap is 640**, ten times greater. Its smaller side is 96800, versus 8736 for the earlier gap-64 case. At this budget it is the optimum: the following direct replay checks all allowed pairs. The next new gap-64 candidate does not enter until budget 704544, at (537,1312), as follows by solving 21a−275(b/32)=±2 with a,b/32 odd. The square (275,672) also meets the valuation requirement, but is deliberately not ranked among nonsquare shapes.

```js
const w=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,
         4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960];
const products=[...new Set(w.flatMap(a=>w.map(b=>a*b)))];
function best(B) {
 let win=null, d=1, m=0;
 for(let b=32;b<=B;b+=64)for(let a=1;a*b<=B;a+=2){
  const x=672*a,y=275*b, g=Math.abs(x-y), s=Math.min(x,y);
  if(!g||g*m>=d*s||products.some(p=>a*p===4435200*b))continue;
  win=[a,b,g,s];d=g;m=s;
 }
 return win;
}
if(JSON.stringify([415,416,51039,51040,704544].map(best))!==
 JSON.stringify([[9,32,2752,6048],[13,32,64,8736],[13,32,64,8736],
                 [145,352,640,96800],[537,1312,64,360800]]))throw Error("valuation records");
```

Three ways to read the distinction: the [signed frieze atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4c32ca07409a9656d92ad367a768795117e87897/abstract-concepts/frieze-tournament-simplex-rotation-return.md) separates return data from the actual action; the [surface observer](https://github.com/eliottcassidy2000/abstract-structures/blob/5fb7d7cf059271f853dc322e53cfc866ba92a35f/abstract-concepts/surface-observer-recovery-from-complement-genus-and-gluing-cycles.md) separates a quotient obstruction from the chosen physical report; and the [marked Mondrian ladder](https://github.com/eliottcassidy2000/math/blob/2c19427d3b656a2df6f8338b4cb73e54410ec5d3/research/mondrian-square-ladder-exact-critical-layer-law.md) treats an exact p-adic valuation as information not generally recoverable from the coarser count. Here the local obstruction is sharp in the limit, but does not pay the finite height cost.
