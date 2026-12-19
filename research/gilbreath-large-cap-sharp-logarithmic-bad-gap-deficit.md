# The large-cap deficit in the Gilbreath bad-gap maximum is K log₂ K + O(K)

[The cap-four transition](https://github.com/eliottcassidy2000/abstract-structures/blob/25ca2f39c15be762c266563c115cae1b6f839024/abstract-concepts/gilbreath-cap-four-to-full-density-bad-gaps.md) gives rate K bad choices per driver at each fixed cap K≥4, and [the sharp small-cap tables](https://github.com/eliottcassidy2000/math/blob/57a0f8107659284b97606c7dffbbf178df49d304/research/gilbreath-cap-four-five-six-sharp-bad-launch-slopes.md) give exact small intercepts. In the regime of growing K, the deficit from the trivial Kn bound is **K log₂ K + O(K)**, uniformly once the width reaches the following explicit threshold. This is a synthetic integer-edge calculation.

Let B(K,n) be the largest number of **positive passing** half-gaps that create a hole over all hole-free lists of n drivers in [0,K]. Write h=ceil(log₂ K) and M=2^h. For every integer K≥4 and n≥h+4,
```
hK−M+1 ≤ Kn−B(K,n) ≤ (h+4)K−M−4.
```
In particular the width threshold is logarithmic, and the interval for the intercept has width exactly 4K−5 regardless of the remaining width.

**Ramp lower bound on the deficit.** In a hole-free driver list, each entry is at most one plus the total of its suffix. The driver j positions back from the terminal end is therefore at most min(K,2^j), where the last driver has j=0. This follows by induction on the suffix mass. Summing gives total mass at most
```
K(n−h) + (1+2+⋯+2^(h−1)) = K(n−h)+M−1.
```
All positive passes lie in 1 through one plus the actual mass. At least the maximal pass is safe, so the number of positive bad passes is at most the mass. This proves the stated lower bound on the deficit independently of the low-state transition.

**Matching leading term with only five safe choices.** The cap-four seed (2,1,4,3,1,1) has five safe launches and rejects every launch from zero through four. Prepend 4,8,…,2^(h−1), stopping before exceeding K (for K=4 there are no doublings). Each prepend translates the five safe launches and doubles the initial forbidden interval, by the exact translation lemma in the cap-four source. At this point the initial forbidden interval ends at M≥K, so every further K-prepend translates the same set of five safe choices, without creating any new safe choice. The seed plus doubling ramp uses h+4 drivers. At width n its upper passing endpoint is M+9+K(n−h−4), and zero is bad. The number of positive bad passes is therefore M+4+K(n−h−4), proving the other inequality. This uses the [marked first-arrival distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md) to track the count of safe choices rather than simply the size of a passing interval.

Thus the forced binary ramp accounts for the full leading large-cap loss. The remaining optimization is an O(K) correction, for which the finite state can matter. It does not constrain which passing launch the next consecutive prime supplies.