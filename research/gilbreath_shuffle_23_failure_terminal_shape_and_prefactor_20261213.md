# Exact terminal shelves on synchronization failure for shuffled 2s and 3s

The [fixed-count nonmerger formula](https://github.com/eliottcassidy2000/abstract-structures/blob/8a70e6218dab46c9c290138a5e7aceb69c1cd47a/concepts/guarded-computation/gilbreath-shuffle-23-exact-survival.md) gives the exponential rate. Keeping the two endpoint run parities gives the exact terminal shape and the parity-dependent leading constant, complementing the [typical adjacent-pair limit](https://github.com/eliottcassidy2000/math/blob/e983dc9d1a7249c26570dcbc9281c893ad462c8d/research/gilbreath-shuffled-coprime-alphabet-joint-shelf-law.md).

Start the common shuffle from all integer heights in [0,3]. Use m≥1 twos and h threes uniformly shuffled, and write r=floor(h/2). On failure to synchronize both parity rails the entire terminal image is a triple. Its two possible shapes have counts
```
                                  lower {0,1,2}          upper {1,2,3}
h=2r                              C(m+r,r)                C(m+r−1,r−1)
h=2r+1                            C(m+r,r)                C(m+r,r)
```
where the upper count is zero for h=0. Divide by C(m+h,h) for unconditional probabilities of those two images. Conditional on failure, for even h the lower triple probability is (m+r)/(m+2r); for odd h it is 1/2.

**Proof.** Every 3 reflects h↦3−h on [0,3]. The first 2 sends the full image to {0,1,2}. A second 2 after an odd number of threes sends the upper triple to {0,1} and both rails are then synchronized; any later fold preserves separation one. A second 2 after an even number of threes leaves the lower triple. Thus survival requires exactly even interior runs, and the last triple is lower or upper according as the final run is even or odd. Assign half of each even run to one of m+1 boxes. When h is even, the initial and final run parities agree, so either distribute r pairs if both are even or r−1 pairs if both odd. When h is odd, exactly one of those runs is odd; both choices leave r pairs. This is the stated stars-and-bars count. It also identifies which rail fails: even initial run leaves the even entrance rail distinct, odd initial run leaves the odd rail distinct.

**Equal counts.** Put m=h=n and ρ=√(3√3/8). The probability of failure is asymptotic to
```
(4/√6) ρ^(2n)     n even,
 √2    ρ^(2n)     n odd.
```
For n=2r the numerator is (4/3) C(3r,r), with denominator C(4r,2r). For n=2r+1 it is 2 C(3r+1,r), with denominator C(4r+2,2r+1). Stirling gives the displayed constants and the common exponential base. In particular conditioning on the rare nonmerge event leaves a parity oscillation: lower versus upper triple has limiting weights 3/4 versus 1/4 for even counts, and 1/2 versus 1/2 for odd counts. Ordinary weak convergence to adjacent terminal pairs does not detect it.

Exactly verified on all 16,369 binary-driver words with m≥1 and total length ≤13, grouping by the 91 choices of (m,h), comparing direct images to both binomial counts. This is a shuffle control, not a model for consecutive prime guides.
