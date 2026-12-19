# The six-index Pollock seam is an equal-sum, equal-product triple problem

The fixed-index-sum reduction in [the dyadic distinctness note](https://github.com/eliottcassidy2000/math/blob/6e927a148fb843f40a799ece46e03551c5295c9e/research/pollock-distinct-dyadic-density-and-logarithmic-fixed-sum-holes.md) gives six deviations with first and third moments zero in the small-Q regime. There is an exact multiplicative dictionary for that fiber, beyond the reflected three-square chart.

Split the deviations into triples A and −B. Then A and B must have equal sums s and equal cube sums. For A=(x,y,z), take the triple of pair sums X=(x+y,x+z,y+z). Its sum is 2s and its product is (s³−x³−y³−z³)/3. Conversely an integer triple X of even total recovers A by subtracting each coordinate from half of its total. Thus matching sum and product, with even total, is necessary and sufficient for the two zero odd moments. The norm mark is independent: for a pair-sum triple of total 2s, the recovered square sum is ΣXᵢ²−s². Keep that mark rather than reducing to the product alone.

## First distinct non-reflected packet

The positive *pair-sum* triples (6,10,14) and (7,8,15) have sum 30 and product 840. They yield the six distinct deviations (-9,-5,-1,0,7,8), up to overall negation. Their squared norm is 220 and their cube and linear sums vanish. The reflected chart does represent Q=110 too, so this is a new packet, not a new target. Scaling by a positive integer k preserves distinctness and moments and gives Q=110k²; shifting by a>9k gives positive octahedral indices, for any singleton not among those six indices.

Below Q=110 there are no distinct non-reflected packets with zero first and third moments. At Q=110 the only such packets are the displayed one and its negative. The following deliberately small exhaustive replay tests only Q≤110. The individual-coordinate bound follows from the square sum, and pairing the lowest three with the highest three counts each sorted packet once.

```python
from collections import defaultdict
from itertools import combinations
from math import isqrt
limit = 110
b = isqrt(2 * limit)
by = defaultdict(list)
for a in combinations(range(-b, b + 1), 3):
    q = sum(x*x for x in a)
    if q <= 2 * limit:
        by[sum(a), sum(x**3 for x in a)].append((a, q))
out = []
for (s, c), left in by.items():
    for a, x in left:
        for d, y in by.get((-s, -c), ()):
            if a[-1] >= d[0] or x + y > 2 * limit:
                continue
            t = a + d
            if t != tuple(-u for u in reversed(t)):
                out.append(((x+y)//2, t))
assert sorted(out) == [(110, (-9,-5,-1,0,7,8)),
                       (110, (-8,-7,0,1,5,9))]
```

The Gilbreath comparison is about gluing, not an arithmetic implication. The [four-start wheel packing](https://github.com/eliottcassidy2000/math/blob/ff510edc624e3a79f2e5e0836c9b549cb85273c5/research/erdos-gilbreath-four-block-packing-and-five-block-fence.md) retains a joint wheel constraint instead of merely checking pairs. Here the joint matching key is (sum, product), and the norm and collision marks still have to be tested on the merged packet. Neither a wheel survivor nor a Pollock packet on one prescribed shell proves global coverage. A concrete next target is a shell and marked singleton where a non-reflected packet succeeds but *every* reflected packet fails.
