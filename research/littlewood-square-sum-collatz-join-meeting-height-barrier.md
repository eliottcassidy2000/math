# The square-root meeting scale improves the logarithmic Collatz join barrier

The [logarithmic two-arm barrier](./weil-square-sum-logarithmic-signed-collatz-join-barrier.md) counts admissible exponent words using a common bound that allows the meeting vertex to be as low as 1, and then counts possible square sums. Conditioning on **where the two arms actually meet** improves the constant and also handles arms that can change sign from one step to the next.

For an edge {x,y} of the square-sum graph on [N], strip initial even factors at no cost. Each subsequent move is u→(3u+s)/2^a, with exact a≥1 and positive odd u, for s=±1. A join means both ends reach the same positive odd z, with total odd-move cost r. For every c below the indicated threshold, the number of square-sum edges admitting a join of cost at most c log₂N is o(N):
- independently fixed signs on the two arms: c_* = 0.1024265006…;
- signs may be chosen separately at every move: c_* = 0.0807173274….

In particular, almost all edges in any spanning square-sum path require more than the corresponding logarithmic budget, or have no such join. No existence of a spanning path or a Collatz convergence claim is needed. The result includes the [one-eighth chord cap](./first-25-chord-cap-square-sum-signed-collatz-density.md) as a restricted set of edges.

## Condition the integer receipt on the common meeting height

Take a shortest witness. Each arm has distinct pre-step states, since cutting a return to the same state preserves the later moves, even for changing signs. If an arm has r_i steps and total halving depth H_i starting at odd u_i≤N, then
```
2^H_i = (u_i/z) 3^r_i product_j (1+s_j/(3u_j)).
```
The final product is at most (r_i+2)^O(1), by summing reciprocals of distinct positive odd integers. Both arms together therefore satisfy
```
H_1+H_2 ≤ 2 log₂(N/z) + r log₂3 + O(log(r+2)).
```
No restriction is made on the maximum intermediate height.

Fix both signed exponent words and initial even lengths. Their affine maps have positive nonzero slopes. There are now two complementary counts:
- For each chosen z, the two endpoints are determined independently by the two inverse affine maps.
- For each chosen square sum k², the two endpoints are determined by the equality of the affine maps and by x+y=k². The determinant is the sum of the positive slopes.

For low meetings in the dyadic bin [N^δ,2N^δ), use at most 2N^δ candidates per word pair. For meetings at least √N, use at most √(2N) candidates per word pair. The two constraints cross exactly at √N. This is the same-address requirement of the [archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) used as a counting restriction rather than merely as validation.

## Entropy and the sharp constant of this bound

Let h₂ be binary entropy and let σ be 0 for fixed signs and 1 for variable signs. For cost at most c log₂N, a low bin with 0≤δ≤1/2 has exponent at most
```
δ + B h₂(c/B) + σc + o(1),   B=2(1−δ)+c log₂3.
```
Indeed positive exponent words totaling at most M count as binom(M,r), the split at r₁ costs only a polynomial in log N, and the initial even lengths contribute O(log²N). Sign choices cost at most four, or at most 2^r in the variable-sign model. In this range the binomial maximum is reached at the upper r cutoff; all low-bin bounds are uniform. The one high bin has exponent at most the same expression at δ=1/2.

The derivative of δ+B h₂(c/B) in δ equals 1+2 log₂(1−c/B), positive throughout the low bins for c≤0.11. Thus the worst bin really is the square-root bin. The sharp threshold of this **counting bound** is the unique root in (0,0.11) of
```
(1+c log₂3) h₂(c/(1+c log₂3)) + σc = 1/2.
```
For example fixed c=0.10 gives exponent 0.99127375…, and variable c=0.08 gives 0.99650463…. There are only O(log N) bins, absorbed by the exponent slack. This does not assert actual endpoint pairs realize the budget. The gains come entirely from retaining the height of the shared meeting, not from assuming independent parities or prime-like cancellations.
