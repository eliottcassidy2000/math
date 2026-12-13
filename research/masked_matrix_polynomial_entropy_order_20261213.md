# A log-polynomial order for every symmetric masked-multiplication block count

This extends [Hadamard's three-block product order](https://github.com/eliottcassidy2000/math/commit/fa07475d777377a463d5a64c05f6f7d2eaf68894), using the same [masked multiplication rate formula](https://github.com/eliottcassidy2000/math/commit/1b7311c338371de6ee08ce3bffadd3166c68a303) as input. No global arithmetic norm claim is added.

Take k positive widths x=(x_i), y=(y_i), with equal sums and equal square sums S. Write Q_x(t)=∏_i(t+x_i) and R(x)=log₂(jS)+½H₂(x_i²/S) for common inner size j. Then the exact rate difference is

    R(y)−R(x) = 2/(S ln 2) · ∫_0^∞ t log(Q_x(t)/Q_y(t)) dt.

Thus Q_x≥Q_y on the nonnegative ray, not identically equal, is a sufficient certificate that R(x)<R(y). In particular, coefficientwise dominance of the elementary symmetric functions e_3,…,e_k certifies the order. Coefficientwise comparison is not necessary; inspecting the polynomial difference on t≥0 can suffice.

If the first k−1 power sums agree (k≥3), only the constant coefficients of Q_x and Q_y differ. The larger product then always means a strictly lower rate, with no simple-root assumption. If D=∏ x_i−∏ y_i>0, and all endpoint widths belong to [l,u], then

    2D/[S ln 2 · (k−1)(k−2) u^(k−2)]
       ≤ R(y)−R(x) ≤
    2D/[S ln 2 · (k−1)(k−2) l^(k−2)].

### Proof

From log x=∫_0^∞[(1+t)^−1−(x+t)^−1]dt and the first two moment equalities, the difference ∑x_i² log x_i−∑y_i² log y_i is −∫_0^∞ t²[(log Q_x)'−(log Q_y)']dt. Indeed x²/(x+t)=x−t+t²/(x+t), and the constant and linear terms cancel. Integrate by parts. The boundary at zero vanishes because widths are positive, and the boundary at infinity vanishes since Q_x/Q_y=1+O(t^−3). The entropy formula now gives the displayed rate identity. For the quantitative bound, integrate log(Q_x/Q_y)=∫_0^D ds/(Q_y+s). The denominator lies between (t+l)^k and (t+u)^k, and ∫_0^∞ t/(t+a)^k dt=a^(2−k)/[(k−1)(k−2)].

### Five blocks: a new certificate no coefficientwise test sees

At width 36 take x=(2,2,9,9,14) and y=(1,4,6,12,13). Both square sums are 366, and Q_x−Q_y=4t²−36t+792=4(t−9/2)²+711, strictly positive. Yet the t coefficient goes in the opposite direction to the other two. Thus R(x)<R(y) without coefficientwise dominance or matching cubic moments. This is not a restatement of the fixed-last-moment product rule.

### The first four-block collision, even matching cubic moments

At width **18**, the four-block masks (1,4,5,8) and (2,2,7,7) both have square sum 106 and cube sum 702. Their products are 160 and 196, so the second has lower rate despite matching not just all three cut ranks but also the cubic moment. The exact bounded census below checks that this is the first positive four-width collision of those three moments and the only pair at width 18. Tensoring the width lists multiplies each power sum, so recursive products keep matching all three power sums and amplify the rate gap linearly.

## Extension to every Frobenius error exponent

The same order extends [Hadamard's three-block reliability comparison](https://github.com/eliottcassidy2000/math/commit/48f40c4117ce82fcc3dc4c5be3d77b7944861232) to arbitrary numbers of blocks, even without matching the cubic moment. For 1<a<2 let C_a=(∫_0^∞ s^(a−2)/(1+s) ds)^−1>0. Substitution gives x^a=C_a∫_0^∞ t^(a−2)x²/(x+t)dt. Taking differences and integrating by parts as above yields

    Σ x_i^a − Σ y_i^a = −a C_a ∫_0^∞ t^(a−1) log(Q_x(t)/Q_y(t)) dt.

Both endpoints vanish, using the same matched moments. Thus strict positive-ray polynomial dominance orders every width power in (1,2), including all powers 2(1+t)/(3/2+t) in the equilateral KL dual. For each positive error exponent choose a finite minimizer of the higher-rate mask's dual, and compare the other dual at that same parameter. At zero error exponent the direct Shannon integral applies. Hence the new unequal-cubic five-block twins are strictly ordered at **every** exponent, not just at the untrimmed endpoint.

### Archive ledger

- [March forward-arc moment spectrum](https://github.com/eliottcassidy2000/math/blob/7471ac92a23a579ffab43582b792a250336e4db4/04-computation/f_poly_moment_analysis.py): identical low moments leave higher observable data invisible; that tournament statistic does not order these block entropies.
- [June observer spectral comparison](https://github.com/eliottcassidy2000/math/blob/b87769d147743d6c21987bb07a4362da728c13f3/05-knowledge/hypotheses/HYP-3722-observer-escape-convergent-not-mediant-spectral-node.md): a positive-parameter rational comparison can retain a deeper invariant after a coarser label ties. The linked global Lonely Runner reduction is open and not used.
- [July formal logarithmic derivative](https://github.com/eliottcassidy2000/math/blob/165e7d7d796583d10e96e34cf0560cdf2f4b128e/04-computation/lean/TournamentH7/TournamentH7/GMC2DvdKFrame.lean): the reusable algebra is the logarithmic derivative of a product; here real positivity and an integral yield a monotonicity conclusion unavailable from the formal identity alone.

```js
function first(){
 for(let w=4;w<=18;w++){
  const by=new Map();const hits=[];
  for(let a=1;a<=w/4;a++)for(let b=a;b<=(w-a)/3;b++)for(let c=b;c<=(w-a-b)/2;c++){
    const d=w-a-b-c,A=[a,b,c,d];
    const key=[2,3].map(k=>A.reduce((s,x)=>s+x**k,0)).join();
    if(by.has(key))hits.push([by.get(key),A]);else by.set(key,A);
  }
  if(hits.length)return [w,hits];
 }
}
if(JSON.stringify(first())!=="[18,[[[1,4,5,8],[2,2,7,7]]]]")throw Error("first collision");
```
