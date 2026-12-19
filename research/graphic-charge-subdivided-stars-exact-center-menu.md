# Exact number of legal center labels for subdivided stars

Extend the [all-prime unequal-arm formula](https://github.com/eliottcassidy2000/math/blob/e56fb2e9016c260206f75ee35d8e890ff3fc762f/research/graphic-charge-subdivided-stars-exact-all-arms-all-primes.md). In dimension d, for arm lengths L_i with L_i+1≤p^d, the largest number of distinct center charges that work with the *same* arm charges is
```
p^d − min_(0≤j≤d) p^j [1+Σ_i floor(L_i/p^j)].
```
This counts choices without moving any arm register, not a correction budget for errors in reading a chosen charge. To demand M choices, the exact condition is that some j≤d satisfy
```
1+Σ_i floor(L_i/p^j)+ceil(M/p^j) ≤ p^(d−j).
```

Let A_i be the distinct arm prefixes, including zero, of size L_i+1. The forbidden center labels are the negatives of their sumset. Its stabilizer H has size p^j. In the quotient, Kneser's lower bound gives at least 1+Σ_i (|A_i mod H|−1) distinct elements, and |A_i mod H|≥ceil((L_i+1)/p^j). Multiply by p^j to obtain the bound. This includes a full sumset by taking j=d.

For attainment choose a minimizing j and restrict each A_i to the preimages of an initial interval of exactly 1+floor(L_i/p^j) base-p quotient labels, taking L_i+1 distinct preimages including zero. In the additive digit model each label of a sum is at most the ordinary sum of its input labels, because reductions mod p only subtract nonnegative multiples of p. Thus the resulting sumset has size at most the displayed minimum, and the lower bound forces equality. Successive differences install those prefixes on the arms. For example in F_3^2 two length-three arms permit exactly two center choices, whereas three length-three arms permit none. The prior single-center criterion is M=1.
