# A sparse variable-clock receipt recovers elapsed switch times and break sizes

Use the [variable-length slope-one wheel](https://github.com/eliottcassidy2000/math/blob/e72784cbf28ea2bd3313bcb948b5c140dbf49db2/research/collatz-unknown-macro-lengths-physical-moments-from-one-receipt.md). A switch at reverse elapsed time t_i has positive weight w_i∈{1,2}, and the observed integer moments are M_j=Σ w_i binom(t_i,j). If at most d macros switch, one ending receipt modulo Q^(2d) recovers **every nonzero switch time and its weight**, using the neutral starting receipt and a bound on total time, but without knowing the individual macro lengths. This extends the [unweighted sparse ordinal result](https://github.com/eliottcassidy2000/math/blob/71cf0c5401e16fc8f374baf8e072421765fea05d/research/collatz-slope-one-sparse-switch-reconstruction.md). It does not identify neutral subdivisions or unknown total time.

First convert M_0,…,M_(2d−1) into the integer power moments p_j=Σ w_i t_i^j by the binomial-to-power basis change. If m≤d is the actual count of nonzero switches, then the d×d Hankel matrix (p_(i+j)) for 0≤i,j<d factors as a Vandermonde matrix times diag(w_i) times the transpose Vandermonde. The times are distinct and the weights positive, so its rank is m, and its first m by m principal block is invertible. If m=0 there is nothing to decode.

Next solve, for j=0,…,m−1,
```
Σ_(l=0..m−1) p_(j+l) c_l = −p_(j+m).
```
The unique monic polynomial z^m+Σc_l z^l has precisely the t_i as its roots: the polynomial vanishing on those times solves the equations, and invertibility gives uniqueness. Given the times, the first m moments recover the weights by an ordinary Vandermonde solve. All these steps use the lifted integer moments; the calculation does not assume a Vandermonde determinant invertible modulo Q.

For two switches, degree three is already necessary over the alphabet {1,2}. The weighted profiles {(1,1),(4,2)} and {(2,2),(5,1)} both have mass 3, first power moment 9 and second power moment 33, but third moments 129 and 141. Both are realizable by varying macro lengths: choose two active macros whose reverse cumulative times are the requested pair, and prescribe the neutral starting congruence as before. The size of the receipt is O_d(log(T+1)) for total-time bound T.

This decodes sparse active events of the finite integer-path construction, not an arbitrary orbit or its unmarked durations.

The contemporaneous [polynomial-isolation proof](https://github.com/eliottcassidy2000/math/blob/8677d605da50d831730bc9254b3267c6287637cb/research/collatz-variable-macro-sparse-recovery-from-slope-one-moments.md) establishes the same uniqueness and sharp two-switch example. The Hankel version here explicitly computes the unknown support size before locating its positions.
