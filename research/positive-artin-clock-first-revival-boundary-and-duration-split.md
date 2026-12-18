# First revival boundary for the fair-corner clock

The [short-band theorem](https://github.com/eliottcassidy2000/math/blob/d740201b3325201806e0656f8062d3d32feae9a6/research/integer-valued-triangle-artin-grid-exact-root-budget.md) assumes TΩ≤π. In fact the same unique optimum persists on the entire larger region T(δ+Ω)≤2π (unique when Tδ<π), even with phases beyond a half-turn. Conversely, if Tδ≤π and T(δ+Ω)>2π, the full-horizon corner clock is strictly suboptimal. Even the best single shorter duration can then be improved by splitting it in two, at least in the range identified below.

Let r≥2 be the number of spectral labels (including the reference), and all nonzero pair gaps be in [δ,Ω], with 0<δ≤Ω. A fair corner of duration h≤T chooses one label uniformly and allocates time h there, not using the rest of the horizon. With reference ω₀ this gives the multiplier (1/r)Σ_j exp(ih(ω_j−ω₀)). Its exact worst squared modulus is

    1 − 4(r−1)/r² · min_{δ≤v≤Ω} sin²(hv/2).

Indeed there are at least r−1 nonzero gaps, and a single outlier at a minimizing gap realizes equality. If h=T and T(δ+Ω)≤2π, the entire phase interval lies in [Tδ,2π−Tδ], so the minimum is at δ. The [single-outlier lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/e49d03be9bc663ebbde8108adf8ab2a4b3e8844a/abstract-concepts/artin-three-port-positive-clock-budget.md) requires only Tδ≤π. It therefore matches exactly. Its strict merge proof supplies uniqueness when Tδ<π. More generally, with Tδ≤π it suffices that the tested phases, reduced modulo 2π, avoid the open circular arc of radius Tδ about zero; the bands need not form an interval.

If Tδ≤π and T(δ+Ω)>2π, take h=2π/(δ+Ω)<T. Up to T no duration can have δ past π. For h'Ω<2π the smaller of the endpoint chord lengths decides, increases in h' up to h, and decreases after h. For h'Ω≥2π a revival gives modulus one. Hence h is the unique best duration within the fair-corner family, and beats T strictly. This is a continuous-time assertion about the available durations; on a fixed grid h need not be available.

## Splitting the best duration can strictly improve it

Assume Tδ≤π, h<T as above, and α=hδ satisfies cos α>−1/(r−1). Use an equal lottery on h−ε,h+ε with ε>0 small enough that both durations are available. The clock keeps the same reference and uses no additional dimension. On a one-outlier tuple with gap v its squared modulus is either

    |r−1 + exp(ihv) cos(εv)|²/r²
    or |1 + (r−1) exp(ihv) cos(εv)|²/r²,

depending on whether the outlier is the reference. At each endpoint v=δ,Ω (with Ω>δ), the derivative with respect to the real amplitude cos(εv), evaluated at 1, is positive in both cases: the respective signs are those of 1+(r−1)cos α and r−1+cos α. By continuity it stays positive uniformly in neighborhoods of both endpoints for sufficiently small ε. Thus the split improves the modulus there. The closed middle interval remains strictly below the old maximum by uniform convergence as ε tends to zero.

Every tuple that is not a one-outlier tuple has at least r nonzero gaps (for r=2 or 3 the assertion applies only if such a tuple exists). Its squared modulus under the original corner clock is bounded away from the worst case by at least 4 sin²(α/2)/r². Uniform convergence preserves a strict gap for all these tuples as well. Therefore the two-duration lottery beats every fair single-duration corner clock on the full band. For r=3 the sufficient criterion is α<2π/3, equivalently Ω>2δ. This is not a claimed sharp minimax value past the revival boundary.

The [radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md) separates where a test is taken from which zero it names. Here the exact test is the circular distance to zero, not the mere inequality TΩ≤π. The [pressure-period comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/nemenyi-pentagon-global-pressure-and-scale-monodromy.md) is a related warning against discarding the winding mark. The clock calculation supplies neither divisor location nor global descent.

Numerical replay for r=3, [δ,Ω]=[1,5], h=π/3, ε=1/20 (the proof, not the mesh, gives the general strict improvement):

```js
const d=1, O=5, h=Math.PI/3, e=.05, r=3;
const unperturbed=Math.sqrt(1-8/9*Math.sin(h*d/2)**2);
let max=0;
for(let a=0;a<=500;a++)for(let b=0;b<=500;b++){
  const f=[0,a/100,b/100];
  if(f.every(x=>x===0)||f.some((x,i)=>f.slice(i+1).some(y=>x!==y&&Math.abs(x-y)<1-1e-10)))continue;
  for(const pivot of f){
    const phase=f.map(x=>x-pivot);
    const x=phase.reduce((s,v)=>s+Math.cos(h*v)*Math.cos(e*v),0)/r;
    const y=phase.reduce((s,v)=>s+Math.sin(h*v)*Math.cos(e*v),0)/r;
    max=Math.max(max,Math.hypot(x,y));
  }
}
if(max>=unperturbed)throw Error('replay did not separate');
console.log({max,unperturbed});
```
