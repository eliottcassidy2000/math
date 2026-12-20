# Separate the infinite-height Collatz cylinders from bounded survivors

In the [operator solution and prefix height ledger](./collatz-operator-ring-zeckendorf-cylinders-exact-moment-recurrence.md), the infinite-height branch class at length t is exactly the set of words with 3^{s_j}≥2^j at **every** prefix j. This class depends only on the binary counts, not the affine corrections, since all corrections are nonnegative. The bounded-height branch class needs the actual prefix residues and additive charges; it cannot be folded into the former class.

Let α=log_3 2. Under uniform residues modulo 2^t, the parity words are uniform. The infinite-height class has dyadic measure at most
```
exp(−t D(α || 1/2)),    D(α || 1/2)=α ln(2α)+(1−α)ln(2(1−α))
                                     ≈0.0346881852.
```
Indeed any such word has at least αt ones at the final time. Exponential Markov with parameter ln(α/(1−α)) on the binomial count gives the inequality. This is an upper bound on the infinite-height cylinders, not on every bounded surviving integer.

## A direct complement for the bounded class

At its **first** strictly contracting prefix j, write s=s_j. Every earlier positive prefix has 3^{s_i}≥2^i. Since a new odd bit increases the slope by 3/2, the first contracting bit is necessarily even. Immediately before that step the slope is at least one and below two. Since 3^s is odd for s≥0 and 2^j is even for j≥1, the contraction denominator is a positive integer. By the marked affine product,
```
C_j / 3^s = (1/3) * sum_{i<j, b_i=1} 2^i / 3^{s_i}.
```
Every summand is at most one on a first-contracting word, so C_j≤(s/3)3^s. More precisely, the finite non-descent segment in the cylinder consists exactly of seeds ≤ C_j/(2^j−3^s). This is a finite bound independent of the sizes of the later words; additional descendants cannot introduce a larger seed within that cylinder. It identifies exactly which branch of the argument needs number-theoretic control.

The fact that the infinite-height set has dyadic Haar measure zero cannot prove Collatz: positive integers themselves form a countable Haar-null subset of the 2-adics. This is the precise distinction between a small parity family and the absence of stabilized natural-number addresses. No conjectural lower bound is used.
