# Exact paired periods in a cyclic Gilbreath fibre

This refines [Erdős's shore-change bit and fibre size](https://github.com/eliottcassidy2000/math/blob/4d0349ebe2e5a78b1079f83a092a523fe9816ff6/research/erdos-gilbreath-cyclic-two-shore-holonomy-and-hidden-fibre.md) and [Euler's cyclic count](https://github.com/eliottcassidy2000/math/blob/b8a7ef6b77c6d1c0f30780d43b35f7194601cb1b/research/euler-gilbreath-cyclic-parent-fibres-at-all-depths.md). The output is a joint histogram of the least period of the literal ternary parent and the least period of its raw binary lift, conditional on the *entire* visible word. Sites retain their names; there is no quotient by rotation.

## The formula

Write P=Em, E a power of two and m odd, S for shift and N=1+S over F₂. The raw shore b produces the literal row-two height y_i=(Nb)_i+(Nb)_(i+1) with ordinary addition. At every depth d≥3 in the two-shore carrier the visible binary word is w=N^d b. Indeed the unsigned differences of overlapping sums s_i+s_(i+1) give |s_i−s_(i+2)|; once the row is binary, absolute difference is XOR.

Let Π=sum of S^(Ej) for 0≤j<m. Split w into u=Πw and v=w−Πw. Let a be the least k≥0 for which N^k u=0, and let L be the least period of v (use L=1 for zero). Let p(h) be the smallest power of two at least max(1,h).

* If a>0, there is no parent when a+d>E. Otherwise the raw fibre consists of 2^d tapes, all of nilpotent height h=a+d in the Π factor.
* If a=0, the raw fibre has one tape of height h=0 and 2^(h−1) tapes of each height 1≤h≤min(d,E).

Each listed tape of height h has pair

    (least period of y, least period of b)
    = (lcm(L,p(h−1)), lcm(L,p(h))).

The only exception: when w=0 and h=3, place the four raw tapes in the pair (1,4) instead. To turn raw counts into counts of distinct literal parents, divide every bin by two, then subtract one from (1,4) if w=0 and h=3 is present. The h=0 and h=1 contributions, whenever present, must be added before halving.

For example, w=(011)^4 at P=12 and d=3 has four ternary parents. One has pair (3,3), one (3,6), and two (6,12). So the entire visible row of least period three, even together with the number of hidden parents, does not determine which of the lifts changes shore or which raw clock is running. For nonzero u the opposite phenomenon holds: every parent has the same pair, whatever the choice of the hidden kernel element.

## Proof

Π is the projection onto the S^E-fixed part (average over the odd-order subgroup); it is the identity on that part. The cyclic polynomial algebra splits by CRT into F₂[z]/((z+1)^E) and the factor of z^P−1 coprime to z+1. S^E−1=(S+1)^E, so the first summand is exactly im Π. N is invertible on ker Π. Therefore that part of b, Nb, and w has exactly the same period L: an invertible commuting linear operator preserves all shift stabilizers.

On im Π the kernel chain for N has dimensions 0,1,...,E. If u≠0 then exactly height h=a+d can map to u; existence and multiplicity follow by expressing N as multiplication by z+1. For u=0 subtract adjacent kernel sizes to count each height. On this summand every period divides E and hence is a power of two; S^(2^j)−1=N^(2^j) gives its exact period p(h). Translation commutes with the decomposition, so the full period is an lcm. The transition Nb lowers positive nilpotent height by one, and y determines Nb uniquely unless y is all ones. The latter happens exactly at the two alternating transitions. Both have raw period four, pure Π height three, and w=0. Complementation acts freely on raw tapes and normally is the only ambiguity in y; the two alternating pairs merge into a single row.

In particular the odd part of the least raw and parent periods is already determined by w: it is the odd part of L, which is also that of the least visible period. All uncertainty about period is on a single binary staircase. The projection plays the role of retaining the side register before taking a quotient; the height layers are successive one-bit extensions, not independent period guesses.

## Exact replay

Enumerated every candidate visible word for P=1,...,14 and d=3,...,10 (262,128 comparisons), including unattainable words. For each raw word apply cyclic XOR d times, compute its literal ternary row by ordinary sums of the transition bits, and insert that row in a set keyed by w and the two periods (minimal periods by direct comparison with shifts). Compare set sizes with the formula above, computing Π by summing shifts 0,E,2E,...,(m−1)E. The displayed example has the same histogram for each rotation of 011.

This is an exact periodic two-shore model result, not an assertion of periodic prime gaps or a proof of the left-wall conjecture.
