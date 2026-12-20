# The exact capped common-tail cone, and a crossed prime-prefix trade

In the length-23 CRT bank let the score be `-1+4Z1-4Z2+Z4`, with `Zj=product(1-jx)` and weights `x=1/(p-27)`. The [unrestricted continuation cone](https://github.com/eliottcassidy2000/abstract-structures/blob/48d759e7f3e0f1823418f8a710fc9f5037192011/abstract-concepts/gilbreath-crt-common-tail-continuation-cone.md) compares equal-mass prefixes without reading either greedy continuation. Here is its **exact refinement at a fixed fresh-weight cap**, plus an actual equal-mass three-for-three prime trade with crossed partial sums. The cap calculation is an exact relaxation, not a decision of all ties in the [finite roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md).

## The entire convex hull of the capped readout

For a finite suffix of real weights in [0,h], with 0<h<1/4, put `Pj=product(1-jx)` over the suffix and write `v=P2/P1, w=P4/P1`. Define `r=(1-2h)/(1-h)`, `s=(1-4h)/(1-h)`. The closed convex hull of the attainable (v,w) is exactly the convex hull of
```
(0,0),     (r^k,s^k) for k=0,1,2,...
```
Hence a difference of signed prefix products (a,b,c) is nonnegative on every common capped tail iff
```
a >= 0,      a + b r^k + c s^k >= 0 for every integer k >= 0.
```
This is an effective rational test: if a>0, continue only until |b|r^k+|c|s^k<a, after which all inequalities hold. If a=0, a negative b always loses eventually; otherwise check k=0, since dividing by r^k leaves the constant b plus the decreasing-scale term c(s/r)^k. The first difference of the tested sequence has at most one sign change, so one may also jump directly to a possible interior minimum by exponential and binary search on the sign change.

**Proof.** Write t=-log((1-2x)/(1-x)), so t is in [0,-log r]. At fixed v we fix the sum of t. The log of the corresponding w factor is log(3 exp(-t)-2), a strictly concave function on this interval: its second derivative is -6 exp(-t)/(3 exp(-t)-2)^2. Packing t to the cap with at most one fractional slot therefore minimizes w. If r^(k+1)≤v≤r^k, the minimum is
```
w_min = s^k (3v/r^k - 2).
```
That line joins the two adjacent displayed vertices and has slope 3(s/r)^k. The slopes increase with v, so it is the lower boundary of a convex set. Always w≤v by the individual factor bounds. The upper boundary w=v is in the convex hull by mixing (1,1) with (0,0); both are in the closure, and each lower vertex is attained by k copies of h. This proves the hull. Finite prefix approximants extend the nonnegativity to summable infinite tails. If at least two weights lie strictly between zero and h, the lower inequality is strict by a strict two-slot transfer and the upper inequality is strict as soon as one weight is positive. Thus a nonzero functional admitting the certificate is strictly positive on every such genuine suffix. Example: h=1/64, r=62/63, s=60/63, and the functional w-(14/5)v+(14/5)r^3-s^3 touches at k=3, since the slopes on either side straddle 14/5. It is negative at (2/3,0), so the cap strengthens the uncapped cone even before using the smaller remaining mass of a real branch.

On actual equal-mass prefixes compared at a common prime cutoff, use h as the maximum potential suffix weight beyond that cutoff. If the test gives strict improvement, transplant the losing optimizer's own suffix. The new bank is still at the same mass but has a strictly positive score, incompatible with maximality: truncate its tail until the score stays uniformly positive, then use fresh tiny distinct prime reciprocals to add slightly more than the missing mass with a smaller score cost. The reciprocal divergence and the bound 16 per unit mass suffice. This application does not need the two greedy outputs to share a suffix.

## A prime trade beyond the common saturated block

Set K=448190. The denominator lists K(4,14,20) and K(5,7,35) give genuine shifted primes
```
A: 1792787, 6274687, 8963827
B: 2240977, 3137357, 15686677.
```
All six are above 1698349, the end of the common saturated block cited in the [bank envelope](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md). They are disjoint from the subsequently certified common individual primes. Neither triple is claimed to be a survivor of the full roster constraints. The two reciprocal sums equal 13/(35K). The sorted partial sums cross: A leads after one place and B leads after two. Yet A wins with **every shared background** in the crossover mass range [log 2,log 3].

Indeed write e2,e3 for the second and third elementary sums of the traded reciprocals, and Cj for the products over the shared background. The exact comparison is
```
(4C1-16C2+16C4) Delta e2 + (-4C1+32C2-64C4) Delta e3.
```
A has Delta e2<0 and Delta e3>0; the two coefficients have signs negative and positive. Negativity of the first is the usual [pair-transfer inequality](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md), using the same background bounds even with three removed slots: if q=exp(-background mass), then 1/3≤q<21/40, C2/C1≥(24/25)q, and C4/C1≤q^3. Thus the first normalized coefficient is at most 4-16(24/25)q+16q^3, negative at both endpoints of the interval and convex in q. The second is at least -4+32(24/25)q-64q^3, positive at both endpoints and concave. The elementary estimates are log(1-u)≥-u/(1-u) and log(1-u)≤-u, as in the pair-transfer proof; all individual weights are ≤1/64. This is a sign test that decides a genuinely crossed comparison which ordinary majorization does not order. It is not an optimizer tie or a statement about actual prime adjacency.

## Integer replay
```js
function prime(n) {
  if(n<2 || n%2===0) return n===2;
  for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
  return true;
}
const K=448190;
const A=[4,14,20], B=[5,7,35];
if(![...A,...B].map(d=>d*K+27).every(prime))throw Error("prime");
const [a,b]=[A,B].map(t=>[t[0]*t[1]+t[1]*t[2]+t[0]*t[2],t[0]+t[1]+t[2],t[0]*t[1]*t[2]]);
if(a[0]*b[2]!==b[0]*a[2]||a[1]*b[2]>=b[1]*a[2]||a[2]>=b[2])throw Error("moments");
if(!(A[0]<B[0]&&A[2]<B[2]))throw Error("no crossing");
```
