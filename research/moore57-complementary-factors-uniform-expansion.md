# Conditional Moore-57: one complementary 29-factor has uniform expansion above four

**Theorem.** If the degree-57 diameter-two Moore graph exists, take *any* two spanning 29-factors F₁,F₂ whose union is the whole graph. At least one satisfies
[
|delta_F(S)| ge rac{569}{130}min(|S|,3250-|S|)
]
for every S. In particular deleting any edge set of maximum degree four from that selected factor leaves a connected spanning graph. This quantifies and strengthens [Hadamard's complementary-factor argument](moore57-complementary-factors-arbitrary-cut-budget.md), which already gives the exact arbitrary-cut recovery budget for 28 bad reports. It neither improves that exact price nor establishes existence of Moore-57.

Such a pair is supplied by [Heraclitus's matching and 2-factor decomposition](heraclitus_moore57_single_vertex_general_odd_degree_fault_budget.md): remove a perfect matching, split the remaining 56-regular graph into two complementary 28-factors, then adjoin the matching to both. The theorem applies to any choice of that split and matching. The [physical cut atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/physical-cut-detection-one-lie-petersen.md) explains why uniform cut control is valuable, but the statement above is an expansion theorem in its own right.

## Two bad cuts would have too large a common crossing

Let N=3250, h=569/130, and A be the adjacency matrix. Its eigenvalues are 57,7,−8: the Moore counts give A²+A=56I+J. On a shore S of size s≤N/2, the induced directed edge count in the full graph is at most 7s+50s²/N (center the indicator and use eigenvalue 7). Hence each 29-factor has
[
|delta_F(S)|ge (22-50s/N)s.
]
Suppose F₁ and F₂ both violate the expansion bound, on small shores S,T. If x,y are their ±1 sign vectors chosen with nonnegative means a,b, the bound just proved gives
[
0le a,b< (h+3)/25.
]

Set z=x\circ y. The number J of full-graph edges crossing **both** cuts is
[
J=(57N-x^TAx-y^TAy+z^TAz)/8.
]
This is the entrywise expansion of (1−x_u x_v)(1−y_u y_v), with the factor of two for ordered pairs. We have x^TAx≤N(7+50a²), and similarly for y.

The quantized lower bound on the third quadratic is slightly stronger than the spectral floor. Put B=A+8I. It is PSD and its eigenvalues belong to {0,15,65}. Every coordinate of Bz is an odd integer (57 signed neighbors plus an even diagonal term), so ||Bz||²≥N. Since B²≤65B, we have z^TBz≥N/65. Therefore
[
Jge N(35+1/65-50a^2-50b^2)/8.
]
But every common crossing belongs to at least one of the covering factors, so
[
Jle|delta_{F_1}(S)|+|delta_{F_2}(T)|
< hN(1-(a+b)/2).
]
These are inconsistent: 8h=35+1/65, and for u∈{a,b} we have 4h u−50u²≥0 from (50ule2(h+3)le4h). This also explains why using only the worst absolute spectral radius wastes the gain: the two single-cover terms use the eigenvalue *7*, and the common crossing uses *−8*, plus odd parity.

After deleting a maximum-degree-four edge set, any small shore still has at least (569/130−4)s>0 crossing edges. The argument is a complementary-cover result, not a claim that every 29-factor is expanding.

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
console.log('checked all 1625 possible small shore sizes');
```
