# Five fixed separated-confirmation probes have two horizon jumps

In the [rare-square pulse scheduling model](https://github.com/eliottcassidy2000/math/blob/00038d42648cce2bc88a24b32438c0b9e3d8b5b2/research/hadamard-erdos935-separated-rare-square-confirmation-probes.md), take five fixed probes in [0,L] and require two hits at least δ apart. Write w=e^(−δ). The exact coefficient is
```
0                                           L<δ
2w−e^(−L)                                   δ≤L<2δ
max(3w−2w sqrt(w), 3w−w²−e^(−L)/w)          2δ≤L<4δ
4w−3w²                                      L≥4δ, w≤1/2
3w−w²+(1−2w)e^(−(L−3δ))                    L≥4δ, w≥1/2.
```
The jumps at 2δ and 4δ are w(1−sqrt(w))² and w(1−w)². In contrast, the [four-probe schedule](https://github.com/eliottcassidy2000/math/blob/21cb8e556326db2c3902c9dc722fce67b4e6c275/research/euler-erdos935-four-fixed-separated-confirmations.md) has only the jump at 3δ.

## Three windows: one boundary must be shared

Keep the inclusion-minimal confirmation windows; their starts and ends separately increase strictly. With three windows, six endpoints fit into five probes only if at least one right endpoint is also a start. Shrink all lengths to δ, keeping one such shared boundary fixed in its two windows. This does not reduce the pulse event or require more than five probes. The resulting starts may always be sorted, with the same shared boundary; coincident starts are allowed in the upper-bound calculation and cause no issue for the attaining schedules. Let g₁,g₂ be the gaps between starts. The union coefficient is w(3−e^(−g₁)−e^(−g₂)). The shared boundary is exactly one of the conditions g₁=δ, g₂=δ, or g₁+g₂=δ. In the first two cases take the other gap equal to L−2δ. In the third case take both δ/2. Both require L≥2δ. Comparing gives the middle row. There the adjacent-sharing value is already at least the two-window optimum 2w−e^(−L). Below 2δ the two-window optimum is attainable using just four probes, including cases where the intervals overlap.

## Four windows: only adjacent intervals

Four windows force the four adjacent intervals of the probe list. Let a,b,c,d be their lengths, all ≥δ, so L≥4δ. The coefficient decreases strictly in a and d; set both equal to δ. With x=e^(−b), y=e^(−c) it becomes 2w+(1−w)(x+y)−xy. At fixed product xy and x,y≤w, the sum is maximized when one equals w. The resulting objective is affine in xy, with slope (1−2w)/w. Choose the product w² if w≤1/2 and e^(−(L−2δ)) otherwise. This gives the last two rows. At L≥4δ the adjacent-sharing three-window option is already the better of its two options, and comparison shows it is strictly worse than four windows. The jumps follow by evaluating the adjacent formulas at the thresholds.

A higher-layer cluster follows the same schedule after multiplying L and δ by its expiry rate and applying the established rare-event prefactor. The discontinuities concern this limiting fixed-probe optimization, not individual prime counts or a pointwise statement about Erdős #935.
