# The minimal integer side of the square Mondrian strip ladder

The [all-counts perfect-square construction](https://github.com/eliottcassidy2000/math/blob/c19c9260e5178d199ef82169b0ed1d751acbcc0e/research/mondrian-perfect-squares-all-piece-counts-from-24.md) normalizes each stage of the [alternating strip ladder](https://github.com/eliottcassidy2000/each-problem/blob/b343736c7c911f3d03e0dc734b3622371cee357b/mondrian/strict-rectangle-all-counts-from-24-and-forbidden-affine-ratios.md) to a unit square. The least integer factor M_n clearing this *normalized* pattern is different from the least scalar clearing raw rectangular coordinates in [Euler's result](https://github.com/eliottcassidy2000/math/blob/a85b3b237083769b8edc439299a9ac007ab67916/research/mondrian-24-strip-ladder-exact-exponential-scale-rate.md). Its exponential rate is the same but its odd-prime denominator digits need not all survive.

Let n be the number of tiles in the usual vertical-then-horizontal ladder, starting at n=24. For odd p>24 put
```
K=floor(log_p(n−1)).
m=n if n is odd, and m=n−1 if n is even.
b_p(m)=#{j≥1 : floor(m/p^j) is odd}.
```
Then
```
v_p(M_n)=max( b_p(m), K+v_p(n)−b_p(m) ).
```
At every n≥34, writing W_n for the raw width and using the source tile area A=8870400, the exact dyadic law is
```
v_2(M_n)=8+v_2(n)−v_2(W_n).
```
The special horizontal-first 25-square is normalized separately. Compare [Euler's shared-grid result](https://github.com/eliottcassidy2000/math/blob/5fc5992b00333a6faa16c781e986d5cda07c7119/research/mondrian-square-ladder-shared-grid-prime-power-checkpoints.md): an lcm over all stages retains each peak even when the individual exponent later drops.

## Why the two rails have different denominator tests

For a fixed p let μ_x,μ_y be the minimum valuations among raw tile widths and heights. These are also the minima across all raw horizontal and vertical coordinate cut points: each width or height is a difference of two cut points, and each cut point is a sum of tile widths or heights along a suitable section. Thus the exact exponent to clear normalized coordinates is max(0,v_p(W_n)−μ_x,v_p(H_n)−μ_y).

For a prime p>24, original widths and heights are units. Each horizontal addition leaves width unchanged; the vertical additions multiply width by (k+1)/k for even k≥24. Since each p^j is odd, its multiples alternately contribute with plus and minus signs to the sum of width valuations. The first multiple contributing is p^j, with plus sign, and no multiple of p^j occurs below 24. Therefore v_p(W_n)=b_p(m). A horizontal-strip width is one of these width values. The vertical strip appended to reach odd count q has width W_q/q. Every power p^j dividing this odd q occurs in b_p(q), so that strip width also has nonnegative valuation. Hence μ_x=0.

A horizontal-strip height appended immediately after odd count q is A/W_q, of valuation −b_p(q). For q≤n−1 this is at least −K. The lower bound is attained at q=p^K when K>0, because all K floors there are odd and the following horizontal step has occurred. A vertical strip's height has valuation v_p(k)−b_p(k−1), where k=q−1 is its even starting count; this is also at least −K. Thus μ_y=−K (unit originals handle K=0). Substitute v_p(H_n)=v_p(n)−b_p(m) to get the formula. In particular normalization can cancel some, but not necessarily all, of the large-prime powers in the common rectangular scale.

At 2, W_n loses valuation by v₂(k) at every even→odd step, and the newest vertical width has the same valuation as W_n. Thus once v₂(W_n)<0 all the earlier widths have valuation at least v₂(W_n), with equality at that strip, so μ_x=v₂(W_n). The raw heights have μ_y=1 from the original certificate; all original heights are even and at least one is twice an odd integer, later vertical heights increase in valuation, and the first new horizontal height starts at valuation four and later ones cannot decrease. Since v₂(A)=9, the announced dyadic exponent follows.

## Leading asymptotic and an exact difference from the rectangular scale

For √n<p≤n−1, K=1, b_p(m) is 0 or 1, and the formula gives v_p(M_n)=1. For p>n no contribution occurs, and p≤√n contribute O(√n log n) in total to log M_n apart from p=2: for every fixed small odd prime the same alternating calculation has O(log n) variation. By the prime number theorem the large odd-prime contribution is n+o(n). At 2, summing v₂(k) over the even k used in the width rail gives n+O(log n). Thus
```
log M_n = (1+log 2)n + o(n).
```
For example when p=29 and n=842, K=2 (29²=841), m=841 has two odd floors, so v_p(M_n)=2. At n=870, m=869 gives b_p=2, K=2 and v_p(n)=1, so the exponent is again two; at n=872 the exponent drops to one. The drop is possible because the target is a fresh unit-square normalization, not integral retention of all earlier coordinates in one rectangle. These are exact costs of this construction, not a lower bound for every square tiling.
