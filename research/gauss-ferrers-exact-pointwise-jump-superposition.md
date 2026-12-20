# Exact superposition of overlapping Ferrers jump layers

[All weak orders](https://github.com/eliottcassidy2000/math/blob/93843f63141466bc970e3956dca78cd3618b70a6/research/hadamard-ferrers-weak-all-order-jump-law.md) follow by moving the phase shift onto the test function. There is also a pointwise formula: the layers add exactly, even where they overlap. This gives a sharp L¹ price for discarding all jumps below a given ternary depth, with the wrap retained.

Set s=3^(-n)v, delta=(3/8)^n, a(v)=1/[2(1+2s)], n≥2, v∈[1/3,1]. For 0<u<3 let q(u)=Q(u/3), where Q is the right-continuous Cantor quantile of range [0,ell], ell=2/9. Thus q(v)=Q(v)/8 for v<1 and q(1) uses the right side of the wrap. With U(v)=8^(2n)R(s), use the confined integral

    U(v) = 4 integral_0^1 [q(v+3 delta w)-a(v) w]_+ dw .

For a jump at t let q_-(t),q_+(t) denote the two traces. Its term is

    K_t(v) = 0                                      if t≤v,
    K_t(v) = (2/a(v)) { [q_+(t)-a(v)b]_+²
                        - [q_-(t)-a(v)b]_+² }        if t>v,

where b=(t-v)/(3 delta). Then, *exactly*,

    U(v) = 2 q(v)²/a(v) + sum_t K_t(v).

In particular the atom at t=1 contributes for phases just below one; at v=1 it is already in the baseline. Define depth using the first ternary level at which t/3 lies on a grid boundary. If E_m is the sum from jumps of depth greater than m, then for all n≥2 and m≥3 there exist absolute constants c,C>0 with

    c delta (3/8)^m ≤ integral_(1/3)^1 E_m(v) dv
                     ≤ C delta (3/8)^m.

This truncates the *layer*, not the baseline. In particular, even overlapping layers require no signed cancellation estimates. None of these assertions transfer to the actual prime-gap array.

## Proof

The confined integral follows from the [one-cut calculation with the exact slope](https://github.com/eliottcassidy2000/math/blob/25f764f439703e3f7a93c6413ed2ab84c9371cef/research/gauss-ferrers-quantile-uniform-second-correction.md). For fixed w the function [q(u)-a(v)w]_+ is monotone with pure jump variation: its range closure has Lebesgue measure zero, since clipping and translating preserve the null Cantor range closure. Its gain from v to v+3 delta w is the sum of changes at the intervening jumps. These changes are nonnegative, so integrate term by term. A jump contributes starting at w=b, and integration yields the two clipped squares above. The baseline similarly integrates to 2q(v)²/a(v). The formulas remain valid with upper limit infinity because all terms vanish for w>ell/a(v)<1.

Write g_t=q_+(t)-q_-(t). Since the clipped positive part is 1-Lipschitz, each K_t≤4g_t and is supported on a left interval of width at most 3 delta. The total gap mass below depth m is exactly ell (3/8)^m: there are 3^m basic intervals, each with remaining range length ell·8^(-m), all of it occupied by finer gaps. This proves the upper bound.

For the lower bound retain only interior jumps of the prefix interval [4/9,5/9]; its image under division by 3 is one ternary depth-three cell. Throughout that interval the left height has a fixed positive lower bound q0 (take the left limit at 4/9). For 0<t-v<3 delta q0/2 the phase v is still in [1/3,1] (use q0≤ell and delta≤9/64). Then b<q0/2 and a(v)≤1/2. The derivative of (2/a(v))[x-a(v)b]_+² in x for x≥q0 is at least 6q0, so the integral of each such K_t is at least 9 q0² delta g_t. The total mass of finer gaps inside the chosen cell is ell·8^(-3)(3/8)^(m-3), exactly 1/27 of the global finer-gap mass. This proves the claimed sharp order.
