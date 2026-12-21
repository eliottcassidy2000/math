# The one-defect gain selector cannot give sevenfold partners

The [near-twin selector](https://github.com/eliottcassidy2000/math/blob/8a9e3db85395624b769c85b1f381f05bac3dbac3/research/hardy-chan-pak-one-defect-binary-gain-fibers.md) realizes every prescribed positive even increment somewhere, but it cannot force proportional increments large enough for the sevenfold task. For a transitive shadow and the one differing contact, let H_low and H_high be the two Hamilton counts obtained by flipping the edge between the marks. Then
```
H_high − H_low <= H_low+1,
H_high <= 2 H_low+1.
```
In particular neither a prime/7-prime pair nor any sevenfold pair can be realized by this single physical flip, regardless of the horizon and even without a strongness restriction.

Use the [selector notation](https://github.com/eliottcassidy2000/math/blob/8a9e3db85395624b769c85b1f381f05bac3dbac3/research/hardy-chan-pak-one-defect-binary-gain-fibers.md). The ordered old vertices form U, the marks are i,j, and their contact differs only at z, with z→i and j→z. Let
```
A = sum_(x<=z−2) (1−b_x) 2^(z−x−2),
B = sum_(x>=z+2) b_x 2^(x−z−2).
```
The gain is 2(1+A+B). Delete j. The remaining one-tail tournament contains, in the [exact odd-cycle word expansion](https://github.com/eliottcassidy2000/math/blob/b4e94f6e1bd067c4d84bf6f806d4fd3604f769dc/research/weil-chan-pak-one-marked-tail-exact-count-and-dyadic-clock.md), all terms from pairs (x,z) with x<=z−2 and b_x=0, of total contribution 2A. Its count is at least 1+2A. Delete i instead. The corresponding terms from (z,x) give at least 1+2B.

More generally any tournament T with two marked vertices satisfies
```
H(T) >= H(T−i)+H(T−j)−H(T−{i,j}).
```
This is direct inclusion–exclusion on the nonnegative [Grinberg–Stanley odd-cycle packing expansion](https://arxiv.org/html/2307.05569#S7): the right side keeps exactly the packs that avoid at least one mark in their nontrivial cycles. Packs using both marks are extra and nonnegative. For the lower-count orientation the old transitive shadow has count 1, so H_low>=1+2(A+B). Combine this with the exact gain formula.

The point of the bound is specific: broad control over the *difference* does not translate to absolute count placement, because the high binary digits are already present in deletion counts that both orientations must carry. It does not rule out other near-twin detectors or count-preserving windows with different seeds, and it does not restrict the larger Chan–Pak spectrum.
