# Two disjoint repair slabs beat one: exact quadratic and cubic budgets

Put two length-n slabs on the pair line, at indices 0,…,n−1 and D,…,D+n−1, where n is a multiple of eight and D≥n. Keep exactly n/2 distinct flips in each slab. Measure every error against the half-full fractional bank. Say that a bank pays grade k if it keeps all lower binomial moments exact and changes grade k by the indicated amount.

| Grade | Maximum absolute change, two slabs | Attained by distinct flips? |
|---|---:|---|
| 1 | n²/4 | Yes |
| 2 | D n²/8 | Yes |
| 3 | D n³/64 | Yes |

One contiguous slab of **the same total size 2n** can pay n²/2 in grade one and n³/8 in grade two. Thus separation first helps at **grade two**, and helps strictly exactly when there is a gap between the two slabs (D>n). This is a comparison of correction capacities around the stated half-full centers, not a claim that every intermediate integer is reachable.

## Quadratic: separate the mass but keep its barycenter

Use x=j−(D+n−1)/2. For a fixed lower jet, a homogeneous grade-k residual equals the centered ordinary k-th residual divided by k!, since the smaller powers cancel. The dual polynomial for grade two is x². In each slab select the n/2 slots farthest from zero, namely the lower half on the left and the upper half on the right. The set is reflected about zero, so the first moment is exact. The local quadratic changes in the two halves cancel, and moving the right half by D contributes D n²/4 in ordinary square sum. The selects are already distinct; no fractional rounding is needed. The dual bound is exact over the fractional feasible set too, since independently selecting the largest n/2 prices in each slab maximizes the objective and meets the shared lower constraints.

In one 2n-slot slab, the same dual instead selects the two outer quarters. The maximum centered square excess is n³/4, hence grade two n³/8. For grade one count is the only lower constraint, so the independent half selections have value 2·n²/8, whereas the contiguous comparison has value (2n)²/8. Complementing any selection changes the correction sign.

## Cubic: local curvature becomes a distant odd moment

Let c=−D/2 and T=n/4. The dual polynomial is
```
 q(x) = x³ − (3c²+T²)x.
 q(c+t)−q(c+T) = (t²−T²)(3c+t).
```
On the left slab q takes its largest n/2 values on the **middle half** (|t|<T). On the right the maximum is the complementary reflected set, the **two outer quarters**, because q is odd. Both choices are centered in their own slabs, giving zero first residual; the two centered local square residuals are equal and opposite, giving zero global square residual. Their magnitudes are n³/32. Local odd residuals vanish by reflection within each slab. Expanding x³ around the local centers therefore gives 3D n³/32 in ordinary cube sum, or D n³/64 in the Newton coefficient. The dual selection is again optimal in the fractional bank and is itself an exact distinct subset.

For one slab of 2n slots, the monic cubic x³−n²x/2 bounds any grade-three correction by the discrete sum of its absolute values divided by 12. At n=8 this bound is 505/6, so in the eight-plus-eight example at D=16 the exact joint grade-three capacity 128 is larger than what **any** 16 consecutive slots can pay at their half-full center. Asymptotically the bound is n⁴/48+O(n³), by integrating the absolute cubic on [−n,n]. This yields a strict grade-three advantage when D/n stays above 4/3.

## Direct integer check

```js
const n=8,D=16,L=Array.from({length:n},(_,i)=>i),R=L.map(i=>i+D);
const bank=[...L,...R],q=[...L.slice(0,n/2),...R.slice(n/2)];
const c=[...L.slice(n/4,3*n/4),...R.slice(0,n/4),...R.slice(3*n/4)];
const ch=(j,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(j-i+1)/i;return a;};
const jet=A=>Array.from({length:4},(_,k)=>A.reduce((s,j)=>s+ch(j,k),0)-bank.reduce((s,j)=>s+ch(j,k),0)/2);
if(String(jet(q).slice(0,3))!=="0,0,128"||String(jet(c))!=="0,0,0,128")throw Error("joint repair");
```

The [single-slab Chebyshev repair bound](https://github.com/eliottcassidy2000/math/blob/04aebb6fa81c56c3ae0d2c5751eb412589280e39/research/gilbreath-sublinear-repair-slab-exponent-and-sharp-Chebyshev-constant.md) prices one interval. The new effect in the joint zonotope is the center separation D, which converts a local contrast into a higher global moment. The [quota-preserving refit](https://github.com/eliottcassidy2000/math/blob/0729b65cb6d9d8c6ecef2e30ca34ac67bdd0408f/research/gilbreath-newton-saturation-with-named-slab-quotas.md) is relevant to interior targets; the extremal examples here do not require it. These are frozen moment corrections, not statements about a prime tape.
