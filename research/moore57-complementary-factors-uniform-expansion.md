# Conditional Moore-57: one complementary 29-factor has uniform expansion above four

**Theorem.** If the degree-57 diameter-two Moore graph exists, take *any* two spanning 29-factors F₁,F₂ whose union is the whole graph. At least one satisfies
```
|δ_F(S)| ≥ (569/130) min(|S|, 3250−|S|)
```
for every S. In particular deleting any edge set of maximum degree four from that selected factor leaves a connected spanning graph. This quantifies and strengthens [Hadamard's complementary-factor argument](moore57-complementary-factors-arbitrary-cut-budget.md), which already gives the exact arbitrary-cut recovery budget for 28 bad reports. It neither improves that exact price nor establishes existence of Moore-57.

Such a pair is supplied by [Heraclitus's matching and 2-factor decomposition](heraclitus_moore57_single_vertex_general_odd_degree_fault_budget.md): remove a perfect matching, split the remaining 56-regular graph into two complementary 28-factors, then adjoin the matching to both. The theorem applies to any choice of that split and matching. The [physical cut atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/physical-cut-detection-one-lie-petersen.md) explains why uniform cut control is valuable, but the statement above is an expansion theorem in its own right.

## Two bad cuts would have too large a common crossing

Let N=3250, h=569/130, and A be the adjacency matrix. Its eigenvalues are 57,7,−8: the Moore counts give A²+A=56I+J. On a shore S of size s≤N/2, the induced directed edge count in the full graph is at most 7s+50s²/N (center the indicator and use eigenvalue 7). Hence each 29-factor has
```
|δ_F(S)| ≥ (22−50s/N)s.
```
Suppose F₁ and F₂ both violate the expansion bound, on small shores S,T. If x,y are their ±1 sign vectors chosen with nonnegative means a,b, the bound just proved gives
```
0 ≤ a,b < (h+3)/25.
```

Set z to the entrywise product of x and y. The number J of full-graph edges crossing **both** cuts is
```
J = (57N − xᵀAx − yᵀAy + zᵀAz)/8.
```
This is the entrywise expansion of (1−x_u x_v)(1−y_u y_v), with the factor of two for ordered pairs. We have x^TAx≤N(7+50a²), and similarly for y.

The quantized lower bound on the third quadratic is slightly stronger than the spectral floor. Put B=A+8I. It is PSD and its eigenvalues belong to {0,15,65}. Every coordinate of Bz is an odd integer (57 signed neighbors plus an even diagonal term), so ||Bz||²≥N. Since B²≤65B, we have z^TBz≥N/65. Therefore
```
J ≥ N(35+1/65−50a²−50b²)/8.
```
But every common crossing belongs to at least one of the covering factors, so
```
J ≤ |δ_F₁(S)|+|δ_F₂(T)| < hN(1−(a+b)/2).
```
These are inconsistent: 8h=35+1/65, and for u∈{a,b} we have 4h u−50u²≥0 from (50ule2(h+3)le4h). This also explains why using only the worst absolute spectral radius wastes the gain: the two single-cover terms use the eigenvalue *7*, and the common crossing uses *−8*, plus odd parity.

After deleting a maximum-degree-four edge set, any small shore still has at least (569/130−4)s>0 crossing edges. The argument is a complementary-cover result, not a claim that every 29-factor is expanding.

## The same factor guarantees 5,228 crossings beyond 300 vertices

In fact the factor can satisfy both stated expansion and the uniform floor **5,228** for smaller shore size s≥301. This strengthens [Euclid's 5,225 floor](https://github.com/eliottcassidy2000/math/blob/62ef08815c26a8f8cd3db1837148ca07485e8c42/research/moore57-factor-common-cut-spectral-margin.md) and makes the simultaneous choice explicit. Charge each offending cut the quantity |δ_F(S)| + 50Na²/8, where a is its sign mean. The common-crossing bound forces the two charges to sum to at least hN for any pair of offending cuts. But a proportional violation has charge strictly below hN/2 by the previous inequality. A floor violation has at most 5,227 crossings. The small-shore bound forces s≥1130 (the concave bound exceeds 5227 at both 301 and 1129). Therefore a≤990/3250 and the charge is at most
```
5227 + 50·3250·(990/3250)²/8 = hN/2 − 9/13.
```
So each cut type is incompatible with either cut type in the other factor, including the mixed pairing.

## Exact arithmetic replay

```js
const N=3250, p=569, q=130;
if (8*p*65 !== q*(35*65+1)) throw Error('constant');
if (!(p>4*q && p>=3*q)) throw Error('sign');
for(let s=1;s<=N/2;s++){
 if((22*N-50*s)*q < p*N) {
  // a=(N-2s)/N. Compare exactly against 4h.
  if(50*(N-2*s)*q > 4*p*N) throw Error('a upper bound');
 }
}
for(let s=301;s<1130;s++) if((22*N-50*s)*s <= 5227*N) throw Error('floor constraint');
if (13*(p*N/2/q - 5227)*8*N - 13*50*990*990 !== 9*8*N) throw Error('charge');
console.log('checked all 1625 possible small shore sizes');
```
