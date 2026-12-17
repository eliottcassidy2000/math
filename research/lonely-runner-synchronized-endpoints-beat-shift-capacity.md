# Synchronized bad-set endpoints can beat excess shift capacity

The [sixteen-shift packing theorem](https://github.com/eliottcassidy2000/math/blob/e16730328c945fc827ce4095f13f087a198f699c/research/lonely-runner-sixteen-dyadic-shift-packing-census.md) and [dyadic cycle test](https://github.com/eliottcassidy2000/math/blob/fa553de056c3b039f21b0e34c2de595833b5924d/research/lonely-runner-dyadic-four-odd-types-signed-cycle-obstruction.md) concern exact capacity. Here is a different uniform test that works **above capacity**, for any integer threshold denominator N≥4. It keeps where a row changes, not just its largest bad set.

Let the anchors be speeds divisible by N. Suppose they have distance at least 1/N throughout some closed interval I. For an exceptional speed v put g= gcd(v,N). At the N shifts t+j/N, its bad rows (strict distance <1/N) have size at most 2 if g=1, and at most g otherwise. Let C be the sum of these generous maxima over the exceptional speeds. For C≥N put s=C−N.

**Endpoint test.** If some t∈I satisfies
```
Nv t ≡ +1 or −1 (mod g)
```
for a group B of exceptional speeds whose sum of g’s exceeds s, there is a lonely time. Here the congruence requires Nv t to be the specified residue of an integer. For g=1 one bad point remains instead of two at an endpoint; for g≥2 the row contributes zero bad shifts instead of its possible g. Thus the union covers at most C−Σ_(v∈B)g<N shifts; all anchors stay safe. Strict inequality in the bad set is essential.

Indeed, the endpoint equation marks a shift for which the distance is exactly 1/N. The shifted speed phases lie on a grid with spacing g/N, each point repeated g times. An open interval of width 2/N then contains exactly one grid point when g=1 and zero on the other grids when an endpoint is present, proving the capacity drop exactly.

## How to find a marked endpoint in an anchor interval

For one exceptional speed the largest gap of endpoint times is
```
1/(Nv)                   if g=1,
max(2,g−2)/(Nv)          if g≥2 .
```
These are simply the gaps between the residues ±1 on a lattice of period g. Consequently an interval at least that long hits an endpoint. For example if there are a>0 distinct anchors, maximum anchor speed M, and a lower-case witness has separation 1/(a+1)>1/N, the Lipschitz bound supplies a closed interval of length 2(1/(a+1)−1/N)/M. Combining the two inequalities gives a direct fast-exception criterion whenever g>s. No distribution assumption about t is needed.

For several speeds set L=lcm(v:v∈B) and t=z/(NL). The endpoint requirement for v is exactly
```
z ≡ ± L/v   (mod g L/v).
```
Thus all synchronized endpoint times are explicit CRT progressions. A sign choice works iff the pairwise gcd compatibility tests hold for these residues; the progressions then have the common CRT modulus divided by NL as their time period. This lets several small drops beat the excess even when no one speed can do it.

## Concrete above-capacity family at sixteen runners

Use anchor speeds 16,32,…,96 and exception speeds 2h,6h with h odd, plus any seven distinct odd speeds. The ordinary capacity is 18, two above the sixteen shifts. Each even exception has g=2 and drops two at an endpoint, so neither one alone suffices. Their synchronized endpoints are exactly the odd multiples of 1/(32h), since h is the gcd of their odd halves. These have gap 1/(16h). The anchor time t₀=1/112 gives all six anchors distance at least 1/7, so its guaranteed closed margin interval has length 2(1/7−1/16)/96. For every odd h≥39 this interval meets the synchronized progression. The two drops total four, leaving at least two safe shifts regardless of the seven odd speeds. No lower-case conjecture is needed for this explicit family.

For h=39 and odd speeds 1,3,…,13, the pivot is 11/1248 and one resulting lonely time is 89/1248. Direct modular replay:
```js
const v=[16,32,48,64,80,96,78,234,1,3,5,7,9,11,13];
const q=1248,a=89;
const min=Math.min(...v.map(x=>Math.min(a*x%q,q-a*x%q)));
if(min!==89||16*min<q)throw Error("not a witness");
```

The [endpoint-protection archive](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-endpoint-cycle-formal-s384.md) suggested using exact endpoints; [the prior CRT/torsion runner session](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-torsion-crt-feedback-s377.md) suggested synchronizing signed endpoints before taking capacity; and [the prime-grid first-exit construction](https://github.com/eliottcassidy2000/math/blob/24f3cd86b6db26a920520522dcb8b546de526807/research/lonely-runner-prime-grid-tiered-first-exit.md) suggests comparing the anchor margin against the next real event instead of assuming favorable phases. This theorem does not clear the modular prime gates.
