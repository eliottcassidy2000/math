# A signed cycle criterion for the elliptic double-edge trace

[Gauss's marked twist](https://github.com/eliottcassidy2000/math/blob/1ddc99bb10ff05046f2ce30c649fd2245a8250eb/research/gauss-elliptic-double-edge-chebyshev-twist.md) links the two local trace factors by b=a(a+3)². On a smooth cycle, this yields a precise sign deciding whether the paired tournament counts determine both trace components or leave one alternating degree of freedom. All claims concern finite-field point counts, not BSD rank.

Fix q of characteristic ≥5. On a periodic orbit a_0,…,a_(l−1) outside the singular and exceptional parameters, let
     
    T_i = T₁(a_i),   Y_i = −1−D_(a_i)(2),
    e_i = χ(−a_i−3),  P = ∏_i (−e_i).

The twist identity says Y_i=T_i+e_i T_(i+1) with cyclic indices. Therefore P=−1 gives a unique solution from the Y_i: one traversal expresses T_0 as an explicit signed sum of Y_i minus T_0. If P=+1 there is one linear consistency equation on the Y_i and one signed degree of freedom in the T_i, at the level of these equations alone. This does not assert that all formal trace choices are attained by curves.

## Cycle sign from the lift

Write a_0+2=t+t^−1, with t paired with its inverse. The split and nonsplit possibilities are t∈F_q^× or t^(q+1)=1. Let d be its multiplicative order. A smooth periodic a has d>2, gcd(d,3)=1; in fact the excluded values a=−1,−3 correspond to d=6,3, and a=0,−4 have d=1,2. The period is the least positive l with 3^l≡σ mod d for σ=+1 or −1. This σ is unique because d>2.

Take v²=t and r=v−v^−1, so r²=a_0. Under v↦v³,
     
    v³−v^(−3)=(a_0+3)(v−v^−1).

After l steps v^(3^l)=δ v^σ, where δ=1 if d is odd and the square root is chosen of order d. If d is even every square root has order 2d and δ=(−1)^((3^l−σ)/d). The product of the marked twist factors a_i+3 along the cycle is consequently δσ, since r changes by that factor on returning. Thus the cycle sign is explicitly

    P = (−χ(−1))^l · χ(δσ).

For each d>2 coprime to 3 dividing one of q−1 or q+1, there are φ(d)/(2l) parameter cycles of that order, and the same sign applies to each. This counts both circuit types without any assumptions on the family trace distribution.

Over F₇ the two-cycle (1,2) has P=−1 and paired raw counts (3,−1), which determine cubic traces (−2,+2). The fixed point a=5=−2 has P=+1: the raw count is identically −1 there, so the paired read alone cannot recover its nonzero cubic trace. [The split/nonsplit second probe](https://github.com/eliottcassidy2000/math/blob/58b2332fa80bab0d1fe86888c6f694862ff68350/research/hardy-elliptic-tournament-split-and-nonsplit-anchor-traces.md) is a separate observation and is not needed on an invertible cycle.
