# Exact mixed-91 positivity radius for the hexagonal Pollock chart

The [two-prime transfer](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md) proves positivity throughout Q<27a² when 91 divides the represented norm. For the same mixed condition the **sharp uniform window** is
```
Q/a² < 27 + (11/179)² = 865228/32041.
```
At equality there is a real obstruction with a=179 and Q=865228. The cutoff is for one fixed-center four-term chart and allows coinciding indices, exactly as in the source's positivity claim. Transferring still preserves both exact figurate totals since the center and norm stay fixed.

## Proof: cover both sides of the positive sector

Set δ=atan(1/(3√3)), ε=atan(√3/7), s=2δ, t=2ε, and let L be 60 degrees. The four unit-orbits supplied by allocating the split 7 and 13 factors have circular gaps s,h,s,g, where h=t−s and g=L−s−t. Using the normalized Eisenstein factors gives
```
(cos h, sin h) = (181, 11√3)/182,
(cos g, sin g) = (179, 19√3)/182.
```
Both are acute, 0<h<g<s, and every orbit in the four-point pattern has one neighbor at distance h or g. Use angle φ measured from the vertical after a unit rotation. For 27≤λ=Q/a²<28, the conditions |x|<a and |y|<3a are precisely
```
β < |φ| < α,  β = arccos(√(27/λ)),  α = arcsin(1/√λ)
```
in the near-vertical sector. The largest orbit gap is 2δ and sin δ=1/√28, so the nearest orbit always has |φ|≤δ<α. If it hits the closed removed interval [−β,β], use that orbit's shorter neighbor. Every point in this removed interval is at distance between h−β and g+β from the corresponding shorter neighbor (with h or g as appropriate). Thus h>2β and g+β<α suffice.

Put u=√(λ−27). An orbit at |φ|=β has normalized coordinates |x|/a=u and |y|/a=3. Shifting its angle outward by g gives the x-coordinate ratio
```
(u cos g + 3√3 sin g) = (179u+171)/182.
```
It is strictly below 1 exactly when u<11/179, or λ<865228/32041; equivalently g+β<α. In the entire applicable window, sin(2β)≤2u/√λ<1/40, while sin h>1/10 and both angles are acute. Thus h>2β. The old argument handles λ<27, and the short-neighbor step also covers λ=27 with the strict wall at φ=0 intact.

## A real sharp endpoint, not just a continuous gap

Take a=179 and Q=865228=4·7·13·2377. It is represented by (x,y)=(11,537); this representative fails the vertical wall with equality. The only first-quadrant representations with x≤a are (11,537) and (179,527), the latter failing the horizontal wall with equality. Sign changes cannot repair either. This four-orbit guarantee is therefore sharp even though this endpoint's norm has a further split factor. The following short replay checks the equality obstruction directly in integers.

```js
const a=179,Q=865228,w=[];
for(let x=0;x<=a;x++){
 const n=Q-x*x;
 if(n%3)continue;
 const y=Math.floor(Math.sqrt(n/3));
 if(3*y*y===n&&x%2===y%2)w.push([x,y]);
}
if(String(w)!=="11,537,179,527"||w.some(([x,y])=>x<a&&y<3*a)||Q%91)
 throw Error("boundary");
```

This exact finite-prime threshold is compatible with [Euler's higher split-depth approach to 28](https://github.com/eliottcassidy2000/math/blob/73f7491b37069ad412b95057717df9c078b5dc4b/research/euler-pollock-approach-outer-radius-with-split-depth.md): the two divisibility marks alone do not force a dense angular bank. It does not settle how often figurate targets land in either chart.
