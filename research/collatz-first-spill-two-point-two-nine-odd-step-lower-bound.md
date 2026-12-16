# First-spill rivals need at least (2.29048…k−O(log k)) odd shortcuts

Continue the [negative-shadow bound](https://github.com/eliottcassidy2000/math/blob/4d504d6fba76474992517cd7d5664b65e6f8a889/research/collatz-first-spill-negative-shadow-unbounded-length-exclusion.md). At the first spill from x=8^k m−5, m≡1 mod 8, a smaller fresh rival for k≥10 must survive beyond its 2k-th reverse odd shortcut, counted from the meeting and including the fresh incoming edge.

At the state z just after that 2k-th odd inversion, the earlier exact product with N≥2 gives
```
z+1 ≥ P(2k−1)·3^(2k−1)m − 1 ≥ [P(2k−1)/6]·9^k m,
P(h)=∏_(i=1)^h (1−1/[3(2i+1)]).
```
Use now a different center, +1 on the **positive** reverse path. An odd inverse multiplies z+1 by 2/3 exactly; an even inverse increases it. If j further odd inversions reach a source below x, then
```
(3/2)^j > [P(2k−1)/6]·(9/8)^k.
```
Since log P(h)=−(log(h+1))/6+O(1), every smaller fresh rival needs at least
```
[2 + log(9/8)/log(3/2)]·k − [1/(6 log(3/2))]·log k − O(1)
 = 2.2904887…·k − O(log k)
```
odd steps, regardless of how many even steps it uses. This is a lower bound, not a matching construction or a global Collatz claim. It composes two separate comparisons: the virtual center −2 before the shadow budget is spent, and the positive centered height z+1 afterwards.

The second spill is different again: (9^k m−5)/4 is 1 mod 3 and has only the even incoming edge in the positive shortcut. There is no fresh incoming arm there at all. This does not forbid a longer receipt with a meeting at another vertex.
