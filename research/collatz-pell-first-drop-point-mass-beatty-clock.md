# Fixed square joins leave a Beatty clock in the *individual* first-drop times

[Euler’s growing-rung Gaussian law](https://github.com/eliottcassidy2000/math/blob/895fcb5d17215bcb9f7afa5c6553334545eff864/research/collatz-pell-growing-rung-gaussian-first-drop.md) and [Shannon’s sharp tail law](https://github.com/eliottcassidy2000/math/blob/d58a785f59110bd501aee64fb539b41357a0cc77/research/collatz-square-marked-pell-transition-sharp-tails.md) estimate cumulative frequencies. The *point masses* have an additional exact feature: entire first-drop times are absent, even arbitrarily near the Gaussian center. On the other times, cyclic cut counting gives matching binomial-order point-mass bounds.

Keep the same two length-32 raw-square rivals on rung k≥15, and sample up to real height H, taking H→∞ for now. Write c=log₂3, b=2c−3=log₂(9/8), and h=bk+c−3>1 for the surviving coefficient credit after the fixed d₀=3k+3 prefix. Let τ be the extra first-drop time. In this height limit the tail is exactly fair by the Pell isometry and the finite affine-exception bound; as before this does not say that every integer seed drops.

## The precise support and its gaps

At the first strict crossing the last step is even (increment +1 in the contracting direction); an odd step has increment 1−c<0 and cannot cross up. If there are m odds among the first r−1 tail bits, a first crossing at r requires
```
h−1 < s=r−1−cm ≤ h,
equivalently    r−1−h ≤ cm < r−h.
```
This interval has length 1<c, so there is at most one integer m. A crossing is impossible for r≤h. For r>h a candidate automatically lies in 0≤m≤r−1. In absolute time d₀+r and total odd count q=m+2k+1, the condition is exactly
```
d₀+r = ceil(c q).
```
Once r>h, **every** time in that Beatty clock occurs with positive limiting frequency. The gaps are 1 or 2, and the frequency of allowed times among the integers is 1/c. The unshifted clock contains both 31 and 32, contains 4 but not 3, and contains 10 but not 11. Those small clock reads are not assertions about the actual adjacent pairs or their separate Pell tape thresholds.

## Point-mass bounds with a fixed fraction of successful endpoint words

Let r>h be allowed, with m and s as above. Define p_r=P(τ=r) in the height limit. Then
```
(ceil(s)/(r−1)) · binom(r−1,m)/2^r  ≤  p_r  ≤  binom(r−1,m)/2^r .
```
The upper bound counts endpoint words followed by the required even bit. Since h>1, s>0 and r−1≥1.

For the lower bound, reverse a prefix word with total s. Its increments are ≤1. Periodically repeat these increments, and let S_i be the resulting partial sums, so S_(i+r−1)=S_i+s. Define M_i=min_{j≥i}S_j. The minima exist since the positive shift s makes the sums grow in the repetition. M_i is nondecreasing, with total increase s over one period. A strict increase can happen only at S_i=M_i; its size is at most one, because M_(i+1)≤S_(i+1)≤S_i+1. Thus at least ceil(s) marked cuts per period are positions from which all accumulated sums are nonnegative. Reversing back, these give rotations of the original word whose partial sums never exceed the terminal s≤h. Double-count all words and cut positions: rotation and reversal are bijections on this labeled word set, so a fraction at least ceil(s)/(r−1) pass the whole prefix test. The final even bit then makes the strict upcrossing. This supplies existence on every allowed clock time as well.

In particular if r=⌊tk⌋ is allowed and t stays in a compact subinterval of (b,∞), the point mass has order
```
k^(−1/2) · 2^(−tk[1−H₂((1−b/t)/c)]).
```
This is a two-sided order estimate, not a claim of an exact asymptotic constant. Near the Gaussian center the allowed times have order k^(−1/2) while adjacent forbidden times have zero limiting mass. The cumulative Gaussian does not resolve this lattice effect.

## Uniform transfer to finite real height, even for rare allowed masses

The [growing-horizon exact rounding estimate](https://github.com/eliottcassidy2000/math/blob/a3a750eae28b0ecc23e89ab2ff91b7e9da131a36/research/collatz-sharp-square-join-pell-height-survivor-law.md) applies here to the event “first drop exactly r.” Its dyadic block error is at most the number of admissible r-bit words, so the *relative* error in the coefficient point count is at most 2^r/M(H), not an absolute error to be compared with a tiny point mass. The discrepancy between arithmetic and coefficient counts is separately O(k+r+1), coming from the finite-height affine bound. Since M(H) is of order 2^(−3k)log H and any allowed point mass is at least 2^(−r), both errors are negligible relatively whenever
```
log₂ log H ≥ (3+t+ε)k,   r=⌊tk⌋,  ε>0.
```
At a forbidden time all actual finite-height occurrences, if any, lie among the O(k+r+1) carry exceptions. This separates frequency in the same marked Pell family from arithmetic exceptions, without substituting a different seed or asserting Collatz for all seeds.

Archive transfers: the [toothpick partner clock](https://github.com/eliottcassidy2000/math/blob/d3bfef486a94011d4a7aa0b0f8ba28ec058362c2/research/gauss-toothpick-partner-clocks-four-vertex-hamilton-family.md) distinguishes named histories from a coarse time marginal; the [hexagonal floor-margin archive](https://github.com/eliottcassidy2000/math/blob/d934794af1aae073e9b0a5c0ddf7bc52d26dc7d4/00-navigation/SESSION-LOG.md) suggests retaining the exact integer crossing rather than its continuous surrogate; the [weighted deck Newton polygon](https://github.com/eliottcassidy2000/math/blob/e6926ed81c3a442c463b0f0a62ae85da5a754bfe/research/tournament-deck-moved-module-newton-polygon.md) separates an envelope from the individual coefficient support. None identifies the underlying systems.
