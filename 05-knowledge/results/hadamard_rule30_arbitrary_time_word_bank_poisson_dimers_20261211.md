# Arbitrary Rule 30 time-word banks have a Poisson monomer–dimer law

The [all-lag nonforcing estimate](https://github.com/eliottcassidy2000/math/commit/190746b82e3f0d4a0c05aa1105d670ae55f112b7) applies even to nonperiodic words. This yields a joint law for any fixed number K of distinct target words of length w, allowed to change arbitrarily as w grows. Use fair iid input, n consecutive locations, and bounded lambda=n2^(−w).

For targets i,k write p_(ik) for the conditional probability of target i at a site given target k two sites to its right. It is exactly

    p_(ik) = 2^(−1−z_k)

if at every t<w−1 with right bit k(t)=1 the left bit is i(t)=1 XOR k(t+1); otherwise it is zero. Here z_k counts zeros in the first w−1 bits of target k. All other short-lag clusters are negligible.

Form a cluster by linking occupied sites at distance two. With probability tending to one every cluster is a singleton or a pair. Up to O_K(lambda log(w+2)/w) in total variation (including only an O_K(2^(−w)) end correction), the *cluster anchors* and their types are independent Poisson fields, with each interior site having intensities

    dimer (i,k) : 2^(−w) p_(ik),
    monomer i  : 2^(−w) [1−sum_k(p_(ik)+p_(ki))]_+.

Here anchors are the left sites. The Poisson model records the second site of each dimer exactly two lattice steps to the right. In spatial scaling the two sites coincide, but the type pair remains. The intensities are allowed to depend on w; any subsequential limits give the corresponding limiting field. No periodicity or fixed pattern limit is necessary. In particular for a single arbitrary target word the count is Poisson(lambda)+o(1): if its self-pair is possible, every 1 before the last bit must be followed by 0, so z is at least floor((w−1)/2).

## Proof

Write p=2^(−w). Odd lags are independent even for different target words and lags >=2w have disjoint inputs. At even lag 2j>=4 the [all-lag estimate](https://github.com/eliottcassidy2000/math/commit/190746b82e3f0d4a0c05aa1105d670ae55f112b7) bounds the conditional overlap by

    2^(−j) (1−2^(−j))^floor((w−j)/(2j)).

Summing this over j>=2 gives O(log(w+2)/w): for j<=log_2 w use the envelope C 2^(−j) exp(−c w 2^(−j)/log w), whose dyadic sum is O(log w/w); the remaining geometric tail is O(1/w). At the fixed lag four the bound is exponentially small. Any cluster of size >=3 contains occupied sites at lag four, so its probability over the window is O_K(lambda exp(−c w)).

Define an anchor whenever a site is occupied and the site two steps left is not. Mark the anchor by its own type and by the second type if two steps right is occupied. Anchors cannot be two steps apart. Each anchor report has an input window of size at most 2w+4. Summing products and joint probabilities over its disjoint mark types is bounded by the same sums for base occupied sites, except that the lag-two joint term is zero. Add O_K(lambda w p) for product means, odd lags, and the bounded number of extra sites just beyond the old dependence radius. The [local-dependence process Poisson bound](https://doi.org/10.1214/aop/1176991491) gives the stated error for independent Poisson anchors with their exact intensities.

At an interior site the exact dimer mean differs from p p_(ik) only by an omitted three-site event, and the exact monomer mean differs from p[1−sum_k(p_(ik)+p_(ki))] by the same inclusion-exclusion correction. Both errors are O_K(p exp(−c w)), uniformly per site. Taking the positive part cannot increase the error. Independent Poisson fields couple with mismatch bounded by the sum of intensity differences, so these approximate intensities may replace the exact ones. Finally the endpoints of the finite window affect only four lattice sites and contribute O_K(p); all remaining dangling points can be reconstructed from the anchors except on the negligible size-three cluster event.

This law distinguishes a genuine shared clock from a one-depth marginal coincidence. Its nontrivial clusters come entirely from a local lag-two relation; large-lag spectra are compatible with the result but do not create new macroscopic cluster types.
