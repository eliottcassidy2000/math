# An integer zero strip forces triangular growth behind one isolated flag

Use the reverse absolute-difference rule for nonnegative integers: a predecessor step across an output value z has increment +z or −z, but the latter is forbidden if z is odd (it would be an earlier odd downward flag). At depth zero set the terminal five entries to (0,0,1,0,0). This has just the centered odd downward flag at its comparison stage. Consider the right-localized reverse lineage whose parity suffix cycles as in the [two parity lineages](https://github.com/eliottcassidy2000/abstract-structures/blob/921987409f6517cff17350ca64dcbee64da341ea/abstract-concepts/gilbreath-centered-unit-flag-parity-run-obstruction.md), but make **one extra integer hypothesis**: at every reverse depth, all cells before the final three are exactly zero, not merely even.

Then the unique flag-free reverse history in that subclass is

    at reverse depth d:  0^(d+2) · (1, d, d(d+1)/2).

Indeed, writing the current suffix as (1,d,T_d), the first new suffix cell is 1 since its predecessor on the left is zero. The next is 1+d: subtraction is either forbidden by oddness or gives a negative integer (except d=0, when the two results coincide). The last is d+1+T_d=T_(d+1): for d=1,2 the nonzero T_d is odd, while for d≥3 one has T_d>d+1, so again a negative increment is either forbidden or impossible. The d=0 increment is zero. Conversely this entire reverse construction has nonnegative increments at each nonterminal stage, so its forward differences replay exactly. Its parity suffix is 100,111,101,110 at successive depths and then repeats.

For d≥1 the attained height is T_d. Consequently, in any height-B *right-lineage* lift starting from this exact terminal integer row, a positive even in the growing padding must appear by the first d with T_d>B, if the lift reaches that depth. This is exact within the zero-padding subclass: the construction attains all smaller depths. The **reflected parity lineage cannot be treated by just reflecting this integer history**, because reflection reverses the sign of odd increments. In fact its depth-one word would start with three consecutive ones before its zero padding; the last odd must rise into the first exact zero, which is impossible for nonnegative heights. This explicitly locates where the parity reflection and integer sign constraint disagree.

## Three reusable distinctions

- Eliott's simplex/polygonal seed idea appears literally: two successive prefix integrations of the unit give the line d and its triangular sum T_d; the odd-sign rule rules out descending branches in this three-coordinate instance.
- The [two-apex radix obstruction](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/session193_triangulated_proof_20261105/response_rigidity/PROOF.md) suggests preserving the named side of the boundary. Here reflection survives in XOR but not in signed lifts.
- The [overlapping cap-two wall shelves](https://github.com/eliottcassidy2000/math/blob/64a9b5d4d22e60cd01fe73b757c0d47f342b7932/research/gilbreath-anchored-wall-four-overlapping-cap-two-certificates.md) require actual integer caps, not just parity. This example quantifies why substituting a parity-zero shelf can be misleading.

This does not strengthen the unrestricted height-ten crop lower bound, where positive even entries are allowed and the terminal integer values vary. It proves neither an actual-prime gap bound nor a parity/odd-divisibility run estimate. The next question is whether one positive even padding column, transported with the moving boundary, can arrest this growth indefinitely.
