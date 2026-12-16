# Full-star agreement improves the rational double-Gewirtz rank floor to 150

**Conditional on both Gewirtz marks.** This sharpens the [centered Gram bound of 136](https://github.com/eliottcassidy2000/math/blob/117130ab31ce57df070922b30ed1c3cfef0ccd21/research/moore57-double-gewirtz-real-reshuffle-rank-at-least-136.md), using the [four-repeat cap](https://github.com/eliottcassidy2000/math/blob/6d49ecdd4645eac102a4ece9e869c3164ec2668e/research/moore57-double-gewirtz-strip-stabilizers-rational-rank-99.md). The all-characteristic floor is separate; no graph existence claim is made.

Fix a residual strip P and a star that does not contain it. Normalize P to identity. Agreements of the star strips with P partition the 56 slots. A nonidentity Gewirtz automorphism has at most 14 fixed slots; the only counts above six are eight and fourteen. The named group census in the [8- and 9-strip trade veto](https://github.com/eliottcassidy2000/math/blob/1ab27ad6257b5d5b0d35e33307d30aca6fc06865/research/moore57-gewirtz-no-eight-nine-palette-rank-at-least-73.md) proves that two fourteen-fix elements cannot be pointwise disjoint, and neither can a fourteen-fix and an eight-fix element. In an absent star, therefore:

- If there is no fourteen-part, the sum of squared agreement sizes is at most 8·56=448.
- If there is a fourteen-part, every other part has size at most six, and the same sum is at most 14²+6·42=448.

An absent star thus costs at most 448, not 520. With m persistent colors deleted, the N=56(55−m) residual rows have Gram-square trace at most N(4·3136+52·448)=35840N. The known constant eigenvalue is 3136. Removing it before applying Cauchy–Schwarz gives

    rank D ≥ m + 1 + ceil((56N − 3136)² / (35840N − 3136²)).

Exact integer evaluation for 0≤m≤36 gives at least **150**, at m=36. For m≤34 the floor is 157; m=35 was excluded by the separate displacement budget. Thus ranks 150 through 156, if attained, need 36 persistent colors and overlap 2,900. None of those ranks is known to occur.

## Arithmetic replay

```python
from fractions import Fraction
from math import ceil
def lower(m):
    N=56*(55-m)
    return m+1+ceil(Fraction((56*N-3136)**2,35840*N-3136**2))
assert min(map(lower,range(37)))==lower(36)==150
assert min(map(lower,range(35)))==lower(34)==157
```
