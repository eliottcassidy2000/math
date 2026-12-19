# A thinner exact wheel for minimum block conversion

In the [endpoint law](https://github.com/eliottcassidy2000/math/blob/5c2059f166de1853ac4072cc5744fa4a462e26cf/research/erdos-powerful-seam-extreme-residue-atom-asymmetry.md), the exact minimum of the #935/#367 conversion factor has CRT probability exp(-(1/2+o(1))k). This probability transfers with relative error o(1) on any integer window of H starts with k tending to infinity and k≤(2/3−ε)log H.

Use the exact period
```
W_min = ∏_(p≤k/2) p² · ∏_(k/2<p<k) p.
```
For p≤k/2 keep both digits. For k/2<p<k a block of k terms has one or two multiples. One multiple gives local exponent zero. With two multiples their difference is p; they cannot both be divisible by p², so the conversion exponent is at least one. Consequently the minimum at each such prime is attained exactly on the one-multiple classes, independently of the second digit. By CRT the global minimum is attained precisely when each local minimum is attained. Thus its indicator is exactly periodic with the displayed period; no second-digit error estimate is needed. The prime number theorem gives log W_min=(3/2+o(1))k. Each qualifying residue occurs H/W_min+O(1) times on any such window, giving relative O(W_min/H) error even at an exponentially rare event. Contrast the [maximum](https://github.com/eliottcassidy2000/math/blob/51921ed1c799562ae2e038e990718917f75cd2d9/research/erdos-exact-maximizer-smaller-residue-period.md), which can use an even thinner approximate wheel by separately excluding rare second-digit failures.

This concerns the exact minimum of the conversion factor, not the pointwise powerful-part bound.
