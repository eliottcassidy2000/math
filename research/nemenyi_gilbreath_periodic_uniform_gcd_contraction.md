# Uniform periodic-sign saving by contracting at the entire gcd

On the mixed q-periodic flat-nonzero Gilbreath chart, let t be the number of initial nonzero input residues, and n=q−1−floor(t/q) the width of their zero-block index interval. A refinement of the [guaranteed projective-collision method](https://github.com/eliottcassidy2000/each-problem/commit/7524de1f786ab6ae13569c7a3ed894c31e863359) gives the **all-template** bound
```
q ≤ (339/(4π²) − 6) n² + O(n log²(2+n)).
```
Thus the leading saving in t is at least **0.6217335… q^(3/2)**, improving √(27/80)≈0.58095 in the guaranteed-collision estimate. The coefficient here is not asserted sharp. This still assumes strict signs extending to a mixed period of length q and flat nonzero first-fold residue, and is not a general Gilbreath bound.

## Only the turn-only range needs repair

Write D for the least positive magnitude of either inverse-drift target ±(2C)^−1, where C is the sign sum. The [straight-stride range D≤n](https://github.com/eliottcassidy2000/math/blob/8397b0362dcb6e6ff45e840930fb78ad589f9a4d/research/nemenyi_gilbreath_periodic_turn_contractions_straight_stride_frontier.md) already gives the smaller quadratic constant 3/2+9/π²≈2.4119. If D>n, every legal triple is a turn. As in the collision method, it suffices to consider q>10n and q≥13, and then D≤2n. Indeed, set z=A_j/C and s=−σ/(2C) in
```
z(b−a)+2b=2s.
```
At least one of the two start phases z=2,−4 is legal: neither of their triples contains zero and the starts cannot both be the two boundary-invalid positions. They give s≡2b−a or s≡2a−b, so D≤3n. At least one of z=1,−3 is likewise legal, giving 2s≡3b−a or 2s≡3a−b. The difference between the integer sides has absolute value ≤10n<q, so the latter congruence is an exact equality yielding D≤2n. Cases q≤10n already satisfy the displayed bound with an enlarged error constant.

Each turn pins its phase by the projective direction of (u,v)=(D+a,D+b), where (a,b) lies in the centered unit-width-n hexagon |a|,|b|,|a+b|≤n. This is the same as using (D−a,D−b) after a change of coordinate names in the symmetric hexagon. Count directions represented by this translated hexagon; that is an upper bound on the number of turns.

## Drop a vector if its gcd contracts it within the hexagon

For k=gcd(u,v)≥3, contract the vector by (k−1)/k. The result is integral, represents the same F_q-direction, and has smaller norm. It remains in the translated hexagon whenever
```
a,b ≥ (2−k)n/(k−1),          a+b ≥ (4−k)n/(k−1).
```
These conditions are sufficient uniformly for D≤2n: after subtracting the center, the new coordinates are ((k−1)a−D)/k and ((k−1)b−D)/k. The upper bounds become automatic and the worst lower bounds are at D=2n. We may discard every vector meeting the conditions; if its replacement is also discarded, a decrease in norm ensures termination. The projective ratio is unchanged in the residue field because k≤3n<q and k−1≠0. Diagonal points, which are not turns in the first place, affect the count by at most O(n).

Let δ=1/(k−1). At centered scale n=1 the admissible polygon has area
```
A_k = 3 − 5δ + δ²/2 .
```
Indeed, horizontal slices in the sum coordinate h=a+b start at h=−1+3δ, with allowed a-length h+2−2δ until h=δ and 2−h thereafter until h=1. This is a determinant-one coordinate change. Integrating those lengths gives the formula, including k=3 where the first interval is empty.

## Exact leading density of the removable classes

The number of points in this k-th polygon at gcd exactly k is
```
A_k n²/(ζ(2) k²) + O((n/k) log(2+n/k)).
```
For completeness divide by k and count primitive lattice points by Möbius inversion. The region has area A_k(n/k)², perimeter O(n/k) and lies in coordinates bounded by 3n/k. At a further divisor l the lattice-point error is O(n/(kl)+1), by counting boundary unit squares. Summing through 3n/k and adding the tail in the inverse-square main term gives the stated error uniformly in D and k. Since different gcd classes are disjoint, the total error after summing is O(n log²(2+n)).

Direct partial fractions give
```
Σ_{k≥3} 1/k²                         = ζ(2) − 5/4,
Σ_{k≥3} 1/[k²(k−1)]                  = 7/4 − ζ(2),
Σ_{k≥3} 1/[k²(k−1)²]                 = 2ζ(2) − 13/4,
Σ_{k≥3} A_k/k²                       = 9ζ(2) − 113/8.
```
So the removable fraction in area units is 9−113/[8ζ(2)]≈0.41303, and the remaining turn count is at most (113/[8ζ(2)]−6)n²+O(n log²(2+n)). There are at least q−5 legal triples and no straight triples in this range. Combine with the smaller constant for D≤n and t<q(q−n). This quantifies the benefit of allowing the contracting factor to depend on the lattice point rather than fixing a single pair of multiples.

```js
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;}
let proved=0;
for(let n=1;n<=24;n++)for(let D=0;D<=2*n;D++)
 for(let a=-n;a<=n;a++)for(let b=-n;b<=n;b++){
  if(a===b||Math.abs(a+b)>n)continue;
  const u=D+a,v=D+b,k=gcd(u,v);
  if(k<3||(k-1)*a<(2-k)*n||(k-1)*b<(2-k)*n||(k-1)*(a+b)<(4-k)*n)continue;
  const A=(k-1)*(u/k)-D,B=(k-1)*(v/k)-D;
  if(!Number.isInteger(A)||!Number.isInteger(B)||Math.max(Math.abs(A),Math.abs(B),Math.abs(A+B))>n)
   throw Error([n,D,a,b,k,A,B]);
  proved++;
 }
let s=0;for(let k=3;k<=30000;k++){const z=1/(k-1);s+=(3-5*z+z*z/2)/(k*k);}
const zeta=Math.PI**2/6;
if(!proved||Math.abs(s-(9*zeta-113/8))>1e-4)throw Error("contraction replay");
```
