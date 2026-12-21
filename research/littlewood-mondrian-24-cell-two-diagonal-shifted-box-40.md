# One wide-box translation reduces the rational-axis upper bound to 40

The [two-diagonal wrap](https://github.com/eliottcassidy2000/math/commit/95630b568520d2ef178839ad12fe2790659e21bf) gives 45 moves into a tesseract with axes e₀,e₁,(e₂+e₃)/√2,(e₂−e₃)/√2. Move just the second width-two interval to [0,2], keeping the first [−1,1] and the two diagonal normalized intervals [0,1]. The resulting box is still a fundamental domain for the same 24-cell lattice. Two independent rectangle transfers now give **40 distinct net moves**. This improves the bound for the stated rational-axis orientation, not [Weil's free-orientation upper bound of 31](https://github.com/eliottcassidy2000/math/commit/74f97918d63b8fd20ace4f4f23d99be2a665eb41) or [Erdős's aligned upper bound of 54](https://github.com/eliottcassidy2000/math/commit/e50ac74cdc1bae7940708777f6d6c738b5c03f72).

Reduce a,b to [0,1) as before, writing d_a,d_b for their moves. If their sum is even then x₀ does not move, while x₁ moves by 2 on its negative part and 0 on its positive part. If it is odd then x₀ moves by plus or minus 1 to enter [−1,1], while x₁ always moves by +1 into [0,2]. Each of the four diagonal wrap codes therefore has exactly two sublabels, so the intermediate wrap has eight shifts instead of ten. The donor coordinate normalized for the second transfer is now (x₁+δ₁)/2, not (x₁+δ₁+1)/2.

With strict feasibility and exact shift equality there are 73 positive-volume cells, 40 region labels and 40 distinct shifts. All 16 donor/receiver reflection masks yield these same three numbers at this placement. Thus this improvement does not depend on a particular reflection; it changes which turn of the parity seam pays for the wide shift. Continuous placements and other constructions are not exhausted.

## Replay patch

In the [45-move replay](https://github.com/eliottcassidy2000/math/commit/95630b568520d2ef178839ad12fe2790659e21bf), replace the declaration of delta and the donor-line coefficient as follows; the rest of the code is unchanged. Orthant signs `s[i]` are exact field elements.

```js
const delta=[
 odd?neg(s[0]):Z,
 int(odd?1:(sign(s[1])<0?2:0)),
 int(da),int(db)
];
// In the inner j loop:
let xa=mul(s[j],half), xb=mul(add(int(j===0?1:0),delta[j]),half),
    ya=s[i], yb=sub(delta[i],offs[j]);
// For each f=0,...,15, call route(Z,Z,f).
```
