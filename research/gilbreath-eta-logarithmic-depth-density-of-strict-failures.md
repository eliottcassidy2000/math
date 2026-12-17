# Strict eta-order failures have density zero up to logarithmic depth

The [through-fold-eleven census](https://github.com/eliottcassidy2000/math/blob/8245c5e92cbb21facb731af01a74cf7435a89df0/research/gilbreath-eta-folds-eight-through-eleven-64-bit-comparison.md) decides every strict comparison at small fixed depths over a finite prime range. The same comparison is unconditionally correct on almost all prime starts at once, through depths growing like (1−ε)log₂ X, without a maximum-gap theorem.

For a prime start P in [X,2X], at fold t≥2 write R_t(P) for the span of its t+1 consecutive primes. A strict failure needs W_t R_t(P)^2≥8X by the common-scale [Pascal mass estimate](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md); W_t is the sum of the two largest entries in Pascal row t−2 (take the missing second entry as zero). This uses the even-integer margin in the ordinary comparison. For every P, R_t(P) is nondecreasing in t; W_t is also nondecreasing by Pascal's recurrence. So a failure at *any* t≤d requires
```
R_d(P) ≥ sqrt(8X/W_d).
```
This lets us sum over bad starts once, rather than separately for each fold.

By the [prime number theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes16.pdf), for d=O(log X) every such window ends by 3X for sufficiently large X. Each underlying prime gap contributes to at most d of the spans R_d, so their sum is at most 2dX. Hence the number of starts with any strict failure through depth d is O(d sqrt(W_d X)), and the fraction among prime starts is
```
O(d log X sqrt(W_d / X)).
```
For fixed d this gives O_d(sqrt X) bad starts on [X,2X]. Since W_d≤2^(d−2), at d=floor((1−ε)log₂ X) the fraction is O((log X)^2 X^(−ε/2)). At depth log₂ X−(4+ε)log₂ log X it is still o(1) by the same estimate. Using the central-binomial bound W_d=O(2^d/sqrt d) improves the latter cutoff to log₂ X−(7/2+ε)log₂ log X.

The overlap count is the geometric ingredient: unlike a maximum-width fence, it does not let a single large gap pay for unrelated windows, and taking the largest depth keeps the joint comparison event instead of taking a separate union bound for every fold. This result says nothing about original ties, and it does not address the exceptional fixed start at prime 2.
