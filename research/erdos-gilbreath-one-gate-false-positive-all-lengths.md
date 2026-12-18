# Two infinite families where one active gate cannot lift to a hot integer cone

The [one-gate Pascal census](https://github.com/eliottcassidy2000/math/blob/cac8aeef373d25ae5a37613d52ab4c651f88e302/research/gilbreath-one-active-pascal-gate-exact-binomial-census.md) counts tapes with minimum path load one, not tapes that actually sustain heat at initial cap three. The first difference is the [three-site tape 101](https://github.com/eliottcassidy2000/abstract-structures/blob/b7b55ec5e315ace0ede7e216cc1d7e03455ad6ae/concepts/local-update-global-read/gilbreath-101-integer-obstruction-detail.md). Here are two distinct extensions: **1·0^(T−2)·1 for every T≥3**, and **101…01 at every odd T≥3**. Both have minimum load one but force the apex to be at most one for every assignment of initial odd heights in {0,1,2,3}.

Use the [integer lane update](https://github.com/eliottcassidy2000/math/blob/c6db6a5186b0271cb75f8ba3ce0b3a05170ebeed/research/littlewood-gilbreath-binary-lane-gate-cost-and-persistent-spike.md). The child of (a,b) is |a−b|, except that gate 1 with parents 0,h≥2 gives h−2. All heights remain in [0,3]. The child parity is always XOR of the parent parities, and gate 1 always outputs at most two.

## Separated endpoints and a local terminal obstruction

Any gate triangle whose last three rows are **101 → 11 → 0** is cool at cap three, independently of its earlier gates. After applying the row 101, the three remaining odd heights have the form (a,b,c) with a,c≤2. At the next row, if a gate-1 child has height two, its parents must be 3 and 1, so b=3. The other child pairs that same b=3 with a boundary height in {0,1,2}; it is therefore 1 or 2, not 0. If neither child is 2, both are binary. The final gate is zero, and in both cases the last difference is at most one.

The tape with ones only at the two edges produces the same endpoint pattern until there are three sites left. It has a path of load one: grow a zero interval, include one endpoint at length T−1, then include the second endpoint at length T where their two endpoint coefficients cancel. Nonzero input precludes load zero by the endpoint induction: length-one zero, followed by a zero Pascal check at each enlargement, forces the added bit to be zero.

## Alternating endpoints, and why the longest cones still cool

For an alternating tape starting and ending with one the next gate row is all ones and every later row is zero. Start the path at an initial zero gate, then pay one in the second row and nothing afterward.

Write A for the odd-height row after the alternating gates. At even indices A_i≤2 since the gates there are 1. Write B for the next odd-height row, obtained by all-one gates, so B_i≤2 everywhere. If subsequent all-zero gates ever give an apex of height 2, every input in its B-cone must have been 0 or 2. This is the exact extreme-input property of absolute differences: induct on depth, choose the top parent of height 2, whose cone covers all but one site, and use parity at the other parent of height 0 to force that remaining site even (its endpoint Pascal coefficient is one). At depth zero the property is immediate.

Thus a hypothetical hot apex forces B all even, so the parities of adjacent entries of A agree. If all of A is even, B is identically zero: the pairs 0/2 cannot produce anything but zero at gate 1. If all of A is odd, put Q_i=1 if A_i=3 and 0 if A_i=1. Then B/2 is the XOR difference of Q. The terminal scaled apex is the order-(T−1) Pascal functional of Q. Since T−1 is even, its nonzero coefficients have only even offsets. But Q is zero at every even index, so the apex is again zero, a contradiction. This difference from the all-zero-gate case uses the actual integer threshold, not a probabilistic assumption.

For a separate small-width replay, enumerating all tapes and all cap-three height assignments gives the following counts among load-one tapes:

| T | Load-one tapes | Admit a hot apex |
|---|---:|---:|
| 1 | 1 | 1 |
| 2 | 3 | 3 |
| 3 | 5 | 4 |
| 4 | 8 | 7 |
| 5 | 12 | 10 |
| 6 | 16 | 12 |
| 7 | 20 | 13 |
| 8 | 25 | 17 |

This is an obstruction in the binary-gate model, not a statement about the prime-2 wall.
