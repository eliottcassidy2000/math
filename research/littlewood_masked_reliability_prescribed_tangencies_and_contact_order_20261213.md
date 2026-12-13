# Contact orders survive masked reliability optimization

The [arbitrary transverse-crossing theorem](https://github.com/eliottcassidy2000/math/commit/bb13b7bc7a96eb1d5e450d30108c773e986b34fc) left tangencies open. There is an exact transfer rule: every interior dual zero of order h≥2 produces an optimized contact of **exactly the same order**, at the common tilt exponent. In particular, even orders are tangencies and odd orders cross. No dilution is needed to preserve these roots.

For equal-cut integer masks in the unit equilateral model, it follows that any finite multiset of positive contact orders h_j can be realized at distinct interior error exponents, with no extra equalities, on exactly **4+Σ h_j distinct widths**. The support count is optimal when there is no saturated-tail tie. Simple roots transfer inside explicit disjoint brackets; higher-order roots transfer exactly. No common padding is needed. The geometric-width construction prescribes the dual exponents; it does not prescribe exact numerical locations on the optimized axis.

## Local transfer of a multiple zero

As in the [marked reliability theorem](https://github.com/eliottcassidy2000/math/blob/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2/research/marked_block_matrix_two_error_reliability_curve_20261213.md), work with R_X(η)=min_(λ≥0)(F_X(λ)+2ηλ), subtracting any shared contribution. For nonuniform masks F_X is real analytic with F_X''>0 and F_X'<0 at finite λ. Suppose
```
F_A(λ)−F_B(λ)=c(λ−λ*)^h+O((λ−λ*)^(h+1)),
λ*>0, h≥2, c≠0.
```
Both the values and derivatives agree at λ*. At η*=−F_A'(λ*)/2=−F_B'(λ*)/2 each optimum is λ*, so the optimized values agree.

Interpolate F_t=(1−t)F_B+tF_A. The optimum λ_t(η) is unique and interior near η*. By the implicit function theorem, uniformly in t∈[0,1],
```
λ_t(η)=λ*−2(η−η*)/F_t''(λ*)+O((η−η*)²).
```
Differentiate the optimum with respect to t; stationarity removes the derivative of its argument. Integrating in t gives the identity
```
R_A(η)−R_B(η)=∫_0^1 (F_A−F_B)(λ_t(η)) dt.
```
Consequently the first nonzero term of the difference is
```
c (−2)^h [∫_0^1 F_t''(λ*)^(−h) dt] (η−η*)^h.
```
The integral is positive. This proves the order statement even for h=2, where the two endpoint curvatures may differ, and shows explicitly why the orientation reverses for odd h. Conversely, every non-transverse interior equality comes from such a multiple dual zero, because its derivative vanishes exactly when the two minimizers coincide.

## Every simple root gives one crossing in an exact bracket

This is complementary to the [dual sign-variation argument](https://github.com/eliottcassidy2000/math/commit/5830023015f832e34f0bebd25a0a387598c57805). For any dual zero λ*>0 define η_X*=−F_X'(λ*)/2 for X=A,B. These maps are strictly decreasing. If the root is simple, the two exponents differ. At η_A* the optimized A equals its evaluation at λ*, but B's optimum is strictly below the same value, giving R_A−R_B>0. At η_B* the reverse holds. Inside the bracket of these two exponents, λ_A and λ_B lie on opposite sides of λ*, in a fixed order. Thus R_A−R_B is strictly monotone on the bracket and crosses exactly once. A multiple root gives a singleton bracket with the exact contact order derived above.

The brackets are pairwise disjoint and ordered oppositely to λ*. If a multiple root is adjacent to anything, its two exponents coincide and are a common strict separator by monotonicity of both η functions. For two consecutive simple roots with no multiple root between them, (F_A−F_B)' has alternating signs at the roots. Hence the same endpoint map supplies the nearer endpoints of the two brackets; that map is strictly decreasing. This proves disjointness even when both rates saturate at different thresholds.

There are no other equalities for η>0 provided the duals differ at λ=0. If two minimizing multipliers coincide, the common positive multiplier must be a multiple dual root (a common zero would force a saturated-tail tie). If they differ, optimality gives strictly opposite signs of F_A−F_B at the two minimizing multipliers. A dual zero lies strictly between them. It cannot be a multiple root, because both minimizing multipliers always pass such a root at the single common exponent already identified. A simple root strictly between the minimizing multipliers places η inside its bracket. Thus the list is exhaustive.

For equal-cut widths, D(s)=Σ_A x^s−Σ_B x^s has forced roots at 0,1,2; only s∈(4/3,2) gives positive interior multipliers in the unit equilateral model. A nonzero sum of J exponentials has at most J−1 real zeros counted with multiplicity, by induction using Rolle after dividing by the least exponential. Thus total primal contact order is at most J−4.

## Sharp construction and an exact double contact

Use the [prescribed dual root construction](https://github.com/eliottcassidy2000/abstract-structures/blob/84403a2468714cb582cf9d8d94a26fe75f654508/matrix-tournament/masked-products-prescribed-renyi-crossings.md) with the exponent multiset {0,1,2} plus distinct rationals in (4/3,2), each repeated its required number of times. This uses J=4+Σ h_j widths, without adding any common blocks. The contact transfer gives exactly the requested order at one point in each bracket and excludes extras.

For a pure tangency take width base 4 and P(z)=(z−1)(z−4)(z−16)(z−8)^2. At widths 1,4,16,64,256,1024 its signed multiplicities are −4096,6400,−2752,484,−37,1. The two masks both have 6885 blocks, total width 57600 and 3133440 retained cells. They have a unique optimized equality at the tilt of λ=1/2 (s=3/2), of exact order two. No common blocks are needed. This is a tangency of the optimized spectral rates, not just a tie of the unoptimized Rényi functions.

## Replay of the integer data

```js
let P=[1n];
for(const a of [1n,4n,8n,8n,16n]){
 const Q=Array(P.length+1).fill(0n);
 P.forEach((c,i)=>{Q[i]-=a*c;Q[i+1]+=c;});P=Q;
}
if(String(P)!=="-4096,6400,-2752,484,-37,1")throw Error("coefficients");
for(const [j,target] of [6885n,57600n,3133440n].entries()){
 let a=0n,b=0n;
 P.forEach((w,i)=>{const v=4n**BigInt(i*j);if(w>0n)a+=w*v;else b-=w*v;});
 if(a!==target||b!==target)throw Error("moments");
}
```
