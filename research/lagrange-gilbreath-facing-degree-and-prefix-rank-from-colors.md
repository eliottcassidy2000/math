# Recognizing low facing degree and reading positional budgets

[The quadratic counter](https://github.com/eliottcassidy2000/math/blob/05273ea2bfa65cadda89cf3518081f0214d27f6f/research/lagrange-gilbreath-dyadic-plateau-quadratic-rank-screen.md) prices the total opposite count. For [coarse serial renewal](https://github.com/eliottcassidy2000/abstract-structures/blob/3e7bcc7b058be1040b83ad8314241ec4e890481f/abstract-concepts/gilbreath-whole-row-reset-serial-renewal.md), the location of the j-th live bit matters, so use a prefix version.

## What coarse colors suffice to certify

Suppose the coarse colors and a separate magnitude envelope prove that a normalized row-d window of width 2^m is binary. Let its start be s. Its left-facing register at address j has parity
`A_j = XOR_{i subset (d+j)} b_(s+i)`,
where b is the parity of the original normalized half-gaps, and the subset condition is the binary digit test. Indeed the facing read applies j more differences starting at the leftmost position; absolute value becomes XOR modulo two.

If some raw parities are uncertain but constrained to an affine space u+V, the quadratic premise holds **uniformly** precisely when every read A_j with popcount(j)<m−2 vanishes on u and on a basis of V. For independent unknown parities this reduces to a simple check: each of those forbidden reads avoids the unknown coordinates, and has even parity on the known ones. This certifies quadratic facing support without knowing precise gap magnitudes or all plateau bits. It does not certify the binary magnitude envelope itself. In particular an even-height plateau is not covered just by raw parity; division by its height must be justified separately.

## The position of the j-th live bit

For any fixed passing completion, the opposite live register is evaluations of one quadratic Q on the m-cube. A prefix [0,T) of ordinary binary addresses splits into at most m disjoint axis-aligned subcubes: take the first place where a word is less than T. Fix those leading variables in Q and apply the same rank, radical and sign calculation on the remaining variables. Summing the resulting exact weights gives the prefix count. Binary search then gives the position of the j-th live bit, or shows there are fewer than j. With naive binary elimination this uses O(m^5) field operations after Q is known, instead of scanning 2^m right bits. When completion is still uncertain, the degree may be uniformly certified without the prefix counts being uniform. Varying ranks, radical balance or signs must then be handled before claiming a universal positional bound.
