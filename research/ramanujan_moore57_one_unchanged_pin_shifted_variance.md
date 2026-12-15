# One unchanged pin leaves at least 724 sites at the conditional 52-pin budget

In the hypothetical degree-57 Moore graph, the [three-mark Gram screen](https://github.com/eliottcassidy2000/abstract-structures/blob/a63566fbfc4652b04e9fbe3293697f74360e615b/abstract-concepts/moore57-budget52-three-mark-unchanged-cut.md) leaves 136 possible survivor sizes (642–777) when exactly 51 pins are moved and one is unchanged. Keeping the cut to the unchanged vertex inside the **second moment** reduces these to 54 sizes, **724–777**, in that same screen. The imposed-pin interval remains 52–56, and this does not rule out one unchanged pin. Other screens may additionally reduce the top endpoint.

Let u be the single unchanged vertex outside all moved stars, R the remainder, r=|R|, g=|N(u)∩R| and E=Σ_(x∈R) deg_R(x). For any deleted nonmover w in the open-star union, let t_w be its moved-neighbor multiplicity and w'=(t_w−1). Put D=Σ w'=r−291 and Q=Σ (w')²=2550−D by the same pair design as the [51-move proof](https://github.com/eliottcassidy2000/math/blob/88975d68d109d5ec117169afe0d4ded6ec16ba9e/research/moore-57-52-pin-overlap-second-moment.md). Also put W=Σ_(w∼u) w'=g−6 and Q_u=Σ_(w∼u)(w')². The first identity for W follows by partitioning the 51 moved centers among their common neighbors with u: among the 57 neighbors of u, the 57−g deleted neighbors account for all 51 incidences. If t is the maximum multiplicity, its square sum satisfies Q_u≤(t−1)² floor(W/(t−1))+(W mod (t−1))² by concentrating mass under the cap.

Write A_x=Σ_(w∼x)w' on R. Distinct moved stars initially charge one neighbor per center, so
```
deg_R(x) − 5 = A_x + 1_[x not adjacent to u].
```
Each overlap site w has at least six neighbors outside all moved stars, and only loses one more if adjacent to u. Thus Σ_R A_x≥6D−W and Σ_R A_x²≥6Q−Q_u. Moreover
```
Σ_(x in R∩N(u)) A_x ≤ D−W:
```
indeed a site w adjacent to u has no common neighbor with it, and any other w can have only one. Retaining this distinction rather than bounding the loss for every w gives
```
E ≥ 6(r+D)−2g+6,
Σ_R (deg_R(x)−5)² ≥ 6Q−Q_u + 2E−11r+3g−2D−12.
```
These are necessary for every fixed g. Insert the second line into the same integer endpoint penalty (at threshold j subtract (2j−9)(E−5r) and add (j−5)(j−4)r) and then check the three-mark Gram matrix **at that same g**. The continuum of feasible cuts cannot be sampled independently for the two tests.

## Reproduce as a patch to the existing exact screen

Take the JavaScript replay in the [three-mark note](https://github.com/eliottcassidy2000/abstract-structures/blob/a63566fbfc4652b04e9fbe3293697f74360e615b/abstract-concepts/moore57-budget52-three-mark-unchanged-cut.md). Run only m=51. In the g loop in gram, just before `const G=BigInt(g)`, insert:
```js
if (u===1) {
 if (E<6*(r+D)-2*g+6) continue;
 const W=g-6,q=t-1, QN=Math.floor(W/q)*q*q+(W%q)**2;
 const A=6*(m*(m-1)-D)-QN+2*E-11*r+3*g-2*D-12;
 let ok=true;
 for(let j=5;j<=20;j++){
  const S=3*j*j-j,I=-2*j**3-j*j+j,[N,F]=coeff(j,Math.floor((r-1)/17));
  const P=Math.max(0,A-(2*(j-5)+1)*(E-5*r)+(j-5)*(j-4)*r);
  if(((S+1)*E+(I+1)*r-r*r)*F+N*P>0){ok=false;break;}
 }
 if(!ok)continue;
}
```
The baseline outputs `[51,642,777,6,12,136]`; the patch outputs `[51,724,777,6,12,54]`. The [marked neighborhood atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/petersen-pentagon-pollock-smooth-lifts-and-rule90.md) motivates treating a single unchanged site as a named interaction, not merely a one-unit decrement of a uniform degree cap. The next test is to use the actual degree partition seen from u instead of just a capped square sum; the present result is only a profile filter.
