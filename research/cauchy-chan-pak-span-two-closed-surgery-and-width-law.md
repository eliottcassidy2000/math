# A closed span-two surgery formula and a three-width law

This specializes the [short-reversal two-apex repair](https://github.com/eliottcassidy2000/math/blob/6ba586793fd603613dc24c025e57047317629d5c/research/erdos-chan-pak-strong-short-reversal-two-apex-gap-repair.md) to the reversal that creates one directed triangle among three consecutive spine vertices. It gives an explicit scalar formula (no path-state matrix), and reduces the *all-order strongly connected* span-two subfamily in the [one-apex endpoint gap](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md) to exactly three possible spine widths. In particular the terminal-triangle repair is one boundary of the same expression.

Start with a transitive spine word A u v w B, using bit 1 when the apex beats the vertex. Reverse the chain arc from the u vertex to the w vertex. Let h(C)=1+2Q(C) be the original one-apex count on a subword C, including h(empty)=1. Define a to be the binary value of A (leftmost bit most significant) and b the binary value of the complemented B read from right to left. Put α=1 if A is empty or ends in 0, and β=1 if B is empty or starts in 1. Then the switched count is h(AuvwB)+Δ with

    Δ = 4ab + 2(h(A)+h(B)−α−β)
        +(2−u−v)(a+β) + (v+w)(b+α)
        +(w−u)(a+b+1).

Prefix and suffix values and their Q's give every span-two arc response of one word in O(m) arithmetic. To update prefix Q when appending a zero, add ceil(previous binary-prefix-value/2); appending a one adds nothing. Converse gives the reversed-complement suffix update.

## Why the local formula is exact

Split the Hamilton path before and after the apex. Exterior spine vertices in each part are in their increasing order and the triangle vertices in each part form one contiguous run. The a choices of A assignments are exactly those with a nonempty after-part whose first vertex accepts the arc from the apex. Analogously b counts B assignments with a nonempty before-part whose last vertex can enter the apex.

If all three marked vertices lie before the apex and B's before-part is nonempty and valid, their local order count increases by 2. When B's before-part is empty, the local last mark must be zero; the increase is the number of zeros among the three marks minus the original last-zero indicator, namely 2−u−v. If A's after-part is nonempty valid use a choices independently; if it is empty and B's before-part is nonempty, precisely h(B)−β assignments are valid; if both are empty in these senses, use β. The combined count increase for this case is 2(ab+h(B)−β)+(2−u−v)(a+β). The all-three-after case by converse is 2(ab+h(A)−α)+(v+w)(b+α).

In a split of the triangle only the partition that puts the reversed pair together can change its internal order. When the pair is before the apex and no B vertex is before, the local last mark changes from w to u, giving an increase w−u, times a+v choices for the part after. When the pair is after and no A vertex is after, the first mark changes from u to w, giving the same increase times b+1−v choices. Adding yields Δ. No other assignment changes its local order or boundary tests.

## Sharp width restriction for the gap (three sufficient widths)

Let N=2^r, r≥5, and take the open interval 2N²+3N+1 < H < 2N²+9N/2+1. Write m for the spine size. Then a strongly connected realization of this form necessarily has

    m ∈ {2r+1, 2r+2, 2r+3}.

For the lower bound on m, set U=2^|A|, V=2^|B|, so UV=2^(m−3). Use a≤U−1, b≤V−1, h(A)≤U and h(B)≤V. In Δ the coefficients of a and b outside 4ab are at most 3 and the leftover constant after collecting 2h(A)+2h(B) is at most 1. Hence Δ≤4UV+U+V−1≤5·2^(m−3). Since h<2^m, this excludes m≤2r.

If the triangle is strictly interior in a strong tournament, the very first and last bits must be 1 and 0 (otherwise the vertex is a source or sink). Consequently a,b≥1. In Δ all terms outside (w−u)(a+b+1) are nonnegative, and 4ab≥a+b+1, so Δ≥0. The forced endpoint inversion then gives H≥1+2^(m−2). This excludes all m≥2r+4.

When the triangle is at the left end, the final spine bit must still be 0 (if B is nonempty), and at least one triangle mark must be 1. Here b≥2^(m−4) and the closed formula reduces to

    Δ = 2h(B)−(u+v)β+(v+2w−u)(b+1).

The first two terms sum to a nonnegative number. If u=0 and v=1, the base count is ≥1+2^(m−3) from the final bit, and Δ≥b+1. If u=v=0 then w=1, the base count is ≥1+2^(m−4) and Δ≥2(b+1). If u=1 and v+w>0, Δ≥0 and the forced first/last pair gives base count ≥1+2^(m−2). Finally if (u,v,w)=(1,0,0), direct substitution in h gives h=h(B)+4+4b, so H=3h(B)+3b+3−β≥3·2^(m−4)+5. In all four cases H>3·2^(m−4), excluding m≥2r+4. The terminal case follows by converse.

## Checks and witness

Independent subset DP verified the scalar formula for all 6,152 combinations of words of lengths 3,…,9 and named span-two positions. The span-two family includes a strongly connected tournament with H=131,999, in the gap at N=256, excluded by the complete one-apex chart. Use spine width 17, little-endian integer word 99, reverse the arc from index 1 to 3 (zero-based). The first and final bits are 1 and 0, and the increasing spine path still exists, so it closes through the apex to show strongness. This target is coprime to 3, unlike an unmarked cyclic triangle module. The formula and necessary width bound do not assert complete coverage by span-two or by unrestricted tournaments.
