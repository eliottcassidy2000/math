# One layer suffices for projective-plane verifier saturation

The [projective-plane coalition bound](https://github.com/eliottcassidy2000/math/blob/968b4b2665ce0bbd7c0f9212332ded3d28897530/research/weil-projective-plane-sparse-verifier-exact-loss.md) attains its integer upper bound by a two-level weighting once the uniform baseline is large enough. In PG(2,Q), **one uniform layer already suffices for every remainder**. More generally the same holds in any plane with Q dual lines no three concurrent.

Take points as blocks and lines as installed coalitions. Put v=Q²+Q+1 and k=Q+1. Write packing budget B=ka+j, 0≤j≤Q. The exact maximum for a≥1 is

    M(B) = va                            if j=0,
    M(B) = va + (Q+1)j − Q               if 1≤j≤Q.

Subtract B for the sharp shortfall in the full-product verifier transfer. This is a model result, not a statement about all unmarked tournament cycles.

## Pencil bound and the missing remainder

Let integer point weights have total T=va+u and line sums at most B. The total slack S over all lines is vj−ku. For j=0 simple averaging suffices. At j≥1 simple averaging gives u≤Qj. If u=(Q+1)j−Q+s with s≥1, then s≤Q−j<Q. For every point p, the sum of line slacks through it is kB−T−Q x_p: each other point appears once and p appears k times. These nonnegative pencil sums are all congruent to Q−s modulo Q. Hence their total is at least v(Q−s). But the total is kS, and substitution gives

    kS−v(Q−s) = Q[Q−(Q+1)j−s] < 0.

This proves the desired bound for any projective plane.

## Dual conic construction

Choose exactly k−j lines with no triple concurrency. If m_p is the count of chosen lines through p, set

    x_p = a+1−m_p.

These weights are nonnegative for a≥1. On a nonchosen line the sum of m_p equals k−j, since it meets each chosen line in one point. On a chosen line the sum is Q+k−j, because the self-intersection is counted at all k of its points. Thus the line sums are exactly B or B−Q, respectively. The point total is (a+1)v−k(k−j)=va+kj−Q. This attains the bound with the full slack concentrated on a dual arc, rather than on one heavily weighted pencil.

In PG(2,Q) take the lines whose dual coordinates are [1:t:t²] for t∈F_Q, together with [0:0:1]. A line in the dual plane cuts the finite points in the roots of a polynomial of degree at most two; if it also contains [0:0:1], that polynomial is linear or constant. Thus no three are collinear in the dual, or concurrent in the original plane. No assumption about maximal arcs in the original plane is used.

For order five, the 31-point design at budget eight reaches 38 marks: choose four dual conic lines and count how many pass through each point. The shortfall is 30. The zero-baseline regime is separate: an ordinary maximal arc can matter there, and this construction makes no claim that the upper bound always holds with equality at a=0.
