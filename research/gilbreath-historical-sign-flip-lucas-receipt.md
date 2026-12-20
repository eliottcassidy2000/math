# The historical sign seam has an exact Pascal receipt

[Gauss's wheel quantum](https://github.com/eliottcassidy2000/math/blob/d98ab9056a9cf7a9eb7fa6a82744e27f1382137d/research/gauss-gilbreath-driver-unimodular-wheel-quantum.md) handles a fixed historical sign chamber. [Euler's append receipt](https://github.com/eliottcassidy2000/math/blob/20a5fdb6e1305b95777e59c7d8041fbebe4c9bc1/research/euler-gilbreath-append-sign-seam-modular-receipt.md) treats a changing one-dimensional chain. The same subtraction gives a two-dimensional receipt for the whole historical triangle. It explains exactly what an across-chamber wheel loses before the append is even folded.

Let X_(j,i)=|X_(j-1,i+1)-X_(j-1,i)| be the half-gap difference triangle; write X' for the edited triangle, Delta=X'-X, s'_(j,i) for its comparison signs, and f_(j,i) for the named mask of sign changes relative to X. Then exactly
```
Delta_(j,i) = s'_(j,i)(Delta_(j-1,i+1)-Delta_(j-1,i))
             - 2 f_(j,i) X_(j,i).
```
Hence Delta at any named cell is its signed Pascal-cone sum of the top differences and the signed propagation of every interior source -2 f X, where path signs use the edited comparisons and the left/right signs of the two parent contributions. This formula includes ties (the forcing vanishes when the old height is zero).

In particular suppose all corresponding named **prime positions** agree modulo 8, so all historical top half-gap differences are divisible by 4. Then every Delta is even. Divide by two and reduce modulo 2, where all signed path coefficients agree with unsigned ones. With E_(j,i)=Delta_(j,i)/2 mod 2 the exact recurrence is
```
E_(0,i)=0,
E_(j,i)=E_(j-1,i)+E_(j-1,i+1)+f_(j,i)*(X_(j,i) mod 2).
```
This is a driven Rule 90 array on the triangular geometry. Thus the next bit of a right-edge driver is the XOR of exactly those odd-height sign flips in its cone for which the binomial path count is odd. More explicitly the source at row r and column l contributes to (j,i) iff i<=l<=i+j-r and every binary 1 in l-i is a binary 1 of j-r, by expanding (1+t)^(j-r) over F2. The appended prime-position mark may be included as one more column, so the same receipt can read an append comparison and its upstream history together.

The local four-state addition on the two parent bits is the XOR table (00 and 11 cancel, 01 and 10 survive); the sign-change source is a separately named third input, not an extra parent bit inferred from that table. For example two flips with the same Lucas weight cancel at the selected edge regardless of how far apart they are, while the same two flips can split at another edge. This is a modular equivalence, not a bound on integer height or a statement that all marked patterns arise from primes.
