# Exact target-phase reset costs and the single-seam backtrack toll

The [contracted seam graph](https://github.com/eliottcassidy2000/math/blob/ac7a460a1d188e24d698f124350446a180bfd37b/research/gilbreath-single-seam-reset-unique-shortest-word.md) resolves more than the overall minimum. For w=(01)^((m−1)/2)0, odd m≥3, label forward phases 0,…,m−1. Put R=(m²−3m+4)/2. The **shortest reset to a prescribed terminal phase j** has length

    R + ((j−1) mod m),

and is unique. For any reset to that phase, the excess length has an exact decomposition: the target charge ((j−1) mod m), an integer multiple of m+1 for backward shrinks, and idle/padding reads. In particular no reset of length below R+m+1 can contain a backward shrink in its essential inverse interval trajectory.

## Target charge

In the inverse interval, the singleton for phase j has predecessor positions u and u+1, where u=(j−1) mod m. From length one a shrink would empty the interval and cannot occur. A step when the two inspected letters agree is either forced motion of both or an idle. When they differ, growth is forced. Ignoring idles, the cost from that singleton to the canonical length-two seam state L₂ is exactly u+1:

* u=0 crosses the seam on the first growth and lands directly at L₂.
* 1≤u≤m−2 grows to inspected residues u−1,u+1. These letters agree, since both lie on the alternating part and differ by two. Then the left predecessor reaches and crosses the seam after another u common moves.
* u=m−1 starts with the pair of equal zeros; one common move produces R₁, whose next growth and common motion reach L₂ in m−1 further steps.

After that, the monotone growth costs are independent of the initial target. The cheaper overall reset is the case u=0, so replacing its initial cost 1 by u+1 gives R+u. This also proves uniqueness of the shortest word for each target: no idle or shrink can occur at its minimum, and every step of the remaining path is prescribed.

## Every true backtrack costs m+1

After the first canonical seam state there is one state per interval length. The adjacent transition costs in the contracted graph add to m+1 in either direction. For even l, L_l grows to R_(l+1) at cost l+1, and the reverse shrink costs m−l. For odd l, R_l grows at cost m−l and the reverse shrink costs l+1. The top terminal growth has no reverse because the full circle is already reached; the bottom link to R₁ obeys the same sum rule.

On each link the net number of upward crossings is the one on the required monotone path from L₂ to the full circle, or zero for the bottom link. Every downward crossing therefore pairs with one surplus upward crossing of that same link, costing exactly m+1 beyond the monotone path. Inverse reads that leave the current interval unchanged pay one each. After first reaching the full circle, any further inverse reads are padding (an arbitrary prefix in forward time) and also cost one each. This gives the claimed exact decomposition.

It provides a narrow normal form for comparing one-edit candidates near the clean optimum. It does not prove the [one-edit optimum](https://github.com/eliottcassidy2000/math/blob/2f61bc99330bcb85b9a256b30f920e8e7685a851/research/weil-gilbreath-odd-seam-uniform-one-edit-reset-proof.md), and no assertion is made about occurrence on consecutive primes.
