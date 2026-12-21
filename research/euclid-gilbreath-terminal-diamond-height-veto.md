# A terminal 101 diamond vetoes cheap Gilbreath paths

**Endpoint correction:** the earlier tally of 13 referred to the odd height before the final ordinary step. Five are paired with a surviving even bit of one, leaving [eight actual hot apices](https://github.com/eliottcassidy2000/math/blob/4d18a0bb1a898b31dbd9b23308ce104c9d978ee7/research/fermat-gilbreath-prime-gate-parity-sets-and-three-named-reads.md). The filter counts are unchanged.

The [nested gate-path test](https://github.com/eliottcassidy2000/math/blob/30bde7b662ea48e2a82f22d33428e51f5e8d832f/research/euclid-gilbreath-multiple-gate-nesting-and-sharp-polynomial.md) was only necessary. Here is an actual integer obstruction in the [marked binary lane](https://github.com/eliottcassidy2000/abstract-structures/blob/40917985d3d57660825c720b0cbf190d5d2a2ba5/abstract-concepts/gilbreath-single-gate-binomial-words-and-markov-rate.md). It does not require a single spike or a binary height background.

Use double-step time. On a gate bit c, two height parents a,b give F_c(a,b)=||a−c|−|b−c||. Assume the initial cap is M≥3; the cap never grows. If the last three gate rows are
```
1 0 1
 1 1
  0
```
then the final height is at most M−2. In particular it is binary at cap 3, even if a path with just one charged gate exists.

To prove this, the first row gives three heights u,v,w with u,w≤M−1 and v≤M, because a 1 gate cannot pass M. If v≤M−1, all arguments of the next two gates stay in [0,M−1], so their outputs are both in [0,M−2]. If v=M, the transformed central height is M−1, while the other two transformed heights lie in [0,M−2]. The two outputs instead both lie in [1,M−1]. In either case, their difference at the last zero gate is at most M−2. This bound is sharp for the isolated three-step gadget: start heights (1,0,M,1), yielding (1,M,M−1), then (M−1,1), and finally M−2. At cap 2 the elementary maximum-path test already makes any nonzero tape cold.

## False alarms of arbitrary length

For any T≥3, take the complete T-bit gate tape with ones only at its two endpoints. At every intermediate row of length at least two there are still ones only at its two endpoints, by Pascal propagation (each end contribution has a single descending edge ray within this shrinking cone). The final root gate is zero. There is a predecessor path that stays on an interior gate through length three, pays just one charge at length two, and pays nothing at the root. The minimum is therefore one at every length, yet this tape cannot carry a final height above one at cap three. This exhibits the failure of sufficiency at infinitely many lengths, not just on a tiny counterexample.

To apply the veto using the raw gate word, compute its three outputs at depth T−3; precisely 101 triggers it. These are three linear XOR reads, and the veto avoids reading any height beyond the existing cap. Importantly, the proof uses the shared central height in the two penultimate outputs; treating each possible predecessor chain separately loses the exclusion.

## Finite actual-prime check

On the [exact prime-gap census through two million](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/euclid-gilbreath-actual-prime-two-million-gate-filter.md), the terminal diamond removes an additional 76 of the 1,436 path-test passes at T=6 and 2 of the 190 passes at T=10. It removes none of the seven T=16 passes and none of the eight genuine hot apices at T=6. To replay add a check for g[0]=1,g[1]=0,g[2]=1 immediately before the n=3 update in the published loop, and count hits among the original passes. This is exact finite prime-array evidence, not a leading-wall proof.
