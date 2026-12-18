# Square-box height laws behind the two- and three-direction Pollock charts

**Proved:** In the common-centre reflected charts, the first locally representable radius missed by the bounded square box has a different asymptotic law in dimensions two and three. In two dimensions its ratio to the square of the cap tends to 1. In three dimensions the normalized cutoff is, for all sufficiently large integer caps, an exact nonconstant function of the dyadic mantissa. It has liminf 1 and certified upper bound 239/162. The large-core three-dimensional chart nevertheless works uniformly out to a factor arbitrarily close to 3. These are height statements about the selected charts, not global Pollock bounds.

## An explicit representation extension

Write O(n)=(2n³+n)/3 and T(n)=n(n+1)(n+2)/6. With integer centre c≥2, cap B=c−1 and positive singleton y, the seven-term chart reads

    N = 6O(c) + O(y) + 4c Q,    Q = x₁²+x₂²+x₃²,    |xᵢ|≤B.

Its tetrahedral counterpart is

    N = 4T(c) + T(y) + (c+1)Q,    Q = x₁²+x₂²,    |xᵢ|≤B.

The cubic terms of a reflected pair cancel, and expansion proves both identities exactly. Thus a vertex star of valency d supplies d independent reflected legs; 1+2d slots count the singleton and both orientations of each leg. A marked vertex of C₅ has two legs, one of Petersen has three. The local star is the exact correspondence; no incidence-preserving projection from C₅ to Petersen or global Moore-graph hypothesis is needed.

For every ε>0 there is Kε such that, if Q=4ᵃm is three-square admissible, 4∤m, m≥Kε and 0<Q≤(3−ε)B², then the octahedral chart has a representation with **all seven positive indices distinct**, uniformly in y. Thus a previously sufficient radius Q≤B² can be expanded almost threefold at the price of removing finitely many dyadic cores. To see this, apply [Duke–Schulze-Pillot, Theorem 1 and the genus lower bound](https://www.math.ucla.edu/~wdduke/preprints/lattice2.pdf) to the three-square form: directions equidistribute as admissible m→∞ with 4∤m. The form is anisotropic at 2 but isotropic at every odd prime, and 4∤m bounds the 2-adic valuation. Its genus has one class: a positive definite integral unimodular lattice of rank at most three has a vector of norm squared 1 by Minkowski’s ball bound (take radius just below √2); split off that vector integrally and repeat. Thus the genus lower bound applies to this representation count. Around (1,1,1)/√3 take two small open patches inside the positive orthant with all coordinates strictly below 1/√(3−ε). Choose their coordinate-magnitude projections disjoint from each other (select six distinct coordinates across the two centers), and within each patch choose the three coordinate intervals disjoint. Both patches acquire lattice points for all sufficiently large m. Scale those points by 2ᵃ. The only forbidden radius to avoid y is |y−c|, which can hit the coordinate intervals of at most one patch. This also prevents zero offsets and repeated pairs. The positivity uses B=c−1, not an unrestricted integer parametrization.

The cutoff Kε supplied by this argument is not effective as given. It does not replace [Brady's asymptotic seven-term theorem](https://arxiv.org/abs/1509.04316), nor guarantee an admissible c,y for every N. One can handle any proposed small core m exactly by enumerating the finitely many square triples for m, scaling them by 2ᵃ, and checking cap and singleton together.

## Exact first-miss law in three directions

For three-square admissible m with 4∤m put h(m)=min max |xᵢ| over its representations. Squares modulo 4 force every coordinate of every representation of 4ᵃm to be divisible by 2ᵃ. Hence h(4ᵃm)=2ᵃh(m), including *all* representations, not just one selected lift. Let F₃(B) be the least positive three-square admissible Q missed by the box |xᵢ|≤B. Then

    F₃(B) = min_m m·4^a,   a = max(0, floor(log₂(B/h(m)))+1).

The inequality for a is strict at the marked boundary 2ᵃh(m)=B. In particular F₃(B)>B². The following small explicit witness bank (computed by sorted triples and reproduced below) gives F₃(B)≤(239/162)B² for B≥32. Put B=2ᴶt with 1≤t<2. Each listed core works from the left endpoint up to (not including) the next endpoint, using scale 2^(J−floor(log₂ h)) except for the final m=1, which uses 2^(J+1).

    left endpoint       m      h(m)
    1                 1387      33
    33/32               91       9
    9/8                478      19
    19/16               30       5
    5/4                547      21
    21/16               37       6
    3/2                742      25
    25/16              793      26
    13/8                58       7
    7/4                235      15
    15/8                 1       1

All witnesses have the cap strictly too small on their assigned interval; the largest upper bound occurs at t=9/8 and is 478/324=239/162. This is a proved bound, not a claim it is the best universal constant.

Equidistribution around the diagonal gives m/h(m)²→3 for admissible m→∞, 4∤m; the reverse inequality h(m)²≥m/3 is immediate. If Q=4ᵃm actually misses, Q/B²>m/h(m)². Consequently only **finitely many** m can ever contribute to the minimum for B≥32. For B larger than those finitely many h(m), the exact normalized profile is the lower envelope of the following finite functions of t:

    m·4^(floor(log₂(t/h(m)))+1) / t².

Each changes coefficient only at a dyadic scaling of the one integer h(m). This is an exact eventual dyadic law, not just convergence along subsequences. On any open interval away from its finitely many breakpoints it is a positive constant divided by t², hence nonconstant; the dyadic mantissas of integer caps become dense, so the normalized integer cutoffs do not converge. Their liminf is 1: take B=2ᴶ−1, for which 4ᴶ necessarily misses. Their limsup is strictly greater than 1 and at most 239/162. No effective exhaustive list of the true winning cores is claimed.

## Two directions: no surviving mantissa oscillation

Define F₂(B) the same way but using x²+y². It exceeds B². Every representation of k² with k=3ᵃ7ᵇ forces x,y divisible by k: −1 is nonsquare mod 3 and mod 7, so divide both coordinates by the relevant prime, and repeat. The only remaining norm is 1, so max(|x|,|y|)=k. For each ε>0 and all large B there is such a k with B<k<(1+ε)B. Indeed log 7/log 3 is irrational; a finite initial set of multiples of log 7 modulo log 3 supplies an arbitrarily fine oriented net. Take b from that finite set and use a nonnegative power of 3 to enter the required interval (possible for large B). Thus F₂(B)/B²→1. This is a genuine difference in the behaviour of the two Pollock charts, stronger than counting the axes; changing the centres or using nonlinear charts is still allowed.

## Archive connections

- [Petersen's recursive integer conservation](https://github.com/eliottcassidy2000/math/commit/882dc127466b80f4bb1fc76d25a86f6896cf6b51) suggests retaining an exact normalized parent instead of keeping only its final residue. Here the dyadic parent carries the entire height cost.
- [Golay/Moore marked quadratic code](https://github.com/eliottcassidy2000/math/commit/661414a355008c1ac8a96aceb6d030a42b305c8a) suggests using a separate quadratic read after cancellation: the degree of the star does not read its norm or its arithmetic core.
- [Ramified Pisano comparison](https://github.com/eliottcassidy2000/math/commit/e006bb6c57f4ff2f3e251c8cdc893a48785910a0) suggests storing the phase across reduction. Here forgetting the dyadic mantissa loses an entire nonconstant cutoff.
- The [294-wide lift](https://github.com/eliottcassidy2000/math/commit/82c1f86ec5ae5eb55af8e896069769d598c6f7b0) gave concrete dyadic holes and asymmetric repair. The [balanced prime-centre theorem](https://github.com/eliottcassidy2000/math/commit/4f60851dc15b5110d3e780fd3c85117bef6da02f) puts the radius deep inside the cube to avoid a height failure. The new large-core criterion relaxes the radius restriction without varying the singleton or using an average over centres.

## Replay of the explicit upper bound

In the code all left endpoints are in units of 1/32. Each witness uses normalized scale 1 divided by the supplied b, except the last which uses 2. The worst ratio in each interval is at its left endpoint; comparisons below are exact integer products.

```js
const rows=[[32,1387,33,32],[33,91,9,8],[36,478,19,16],
 [38,30,5,4],[40,547,21,16],[42,37,6,4],[48,742,25,16],
 [50,793,26,16],[52,58,7,4],[56,235,15,8],[60,1,1,0.5]];
for(let i=0;i<rows.length;i++){
 const [l,m,h,b]=rows[i],r=rows[i+1]?.[0]??64;
 let least=Infinity;
 for(let x=0;x*x<=m;x++)for(let y=x;y*y+x*x<=m;y++){
  const z=Math.sqrt(m-x*x-y*y);
  if(Number.isInteger(z)&&z>=y)least=Math.min(least,z);
 }
 if(least!==h||m%4===0||m%8===7||32*h<b*r||
     162*m*32*32>239*b*b*l*l)throw Error(rows[i]);
}
console.log(rows.length);
```
