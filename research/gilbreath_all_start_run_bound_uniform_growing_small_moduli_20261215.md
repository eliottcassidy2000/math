# The all-start Gilbreath run bound is uniform over a growing small-modulus bank

[Lagrange’s two short prime strings](https://github.com/eliottcassidy2000/math/blob/fbed1b65a566e184ef1840ac1a6ac7c3513e77ee/research/gilbreath_fixed_modulus_uniform_run_bound_via_short_prime_strings.md) give an all-start bound at fixed depth and fixed modulus. The same arithmetic input is already uniform over moderately growing moduli: the string length stays fixed, but the sieve theorem allows growing coefficients.

Fix depth d≥0 and 0<ε<5/12. There are c,C,P₀>0 depending only on d,ε such that for every sufficiently large leftmost supporting prime P and **every integer**
```
2 ≤ q ≤ c log log P / log log log P,
```
any constant-residue run modulo q in row d of the folded half-gaps has at most C P^(7/12+ε)/log P cells. The prime location, residue and modulus may all be chosen adversarially. There is no exceptional set of starts. The depth is fixed; this statement does not use or claim short-interval clustering uniform in string length.

## Pay explicitly for the CRT modulus

Apply [Maynard, Dense clusters of primes in subsets, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3), with m=d+2 and margin η=ε/2. It fixes k=k(m,η) and a threshold independent of the particular admissible tuple, provided the positive coefficients are O((log x)^(1/η)), the offsets are nonnegative O(x), and the interval length y lies between x^(7/12+η) and x.

For either a=1 or a=2q−1 use k shifts b_i=a+2qk!i, i=1,…,k. Their span is O_k(q), and they form an admissible tuple. For each nonshift t between the extremes choose a distinct prime s_t bigger than the span and 2q. There are O_k(q) such t. All these primes can be chosen at most C_k q log(2q): the prime number theorem gives a sufficiently large constant for large q, and a larger constant handles finitely many small q. Forcing every nonshift composite by CRT costs
```
G=2q ∏_t s_t,          log G=O_k(q log(2q)).
```
As before choose u∈[0,G) with u=0 mod 2q and u=−t mod s_t. The forms Gn+u+b_i are admissible: they are nonzero modulo primes dividing G, because each s_t exceeds all nonzero differences b_i−t, and the original admissibility applies away from G.

Throughout the displayed q-range, q log(2q)≪c log log P, so choose c so that G≤(log P)^(1/2). The n-interval mapping the full prime hull inside [P,P+P^(7/12+ε)] has left endpoint x≍P/G and length y≍P^(7/12+ε)/G. In particular y/x^(7/12+η)→∞ uniformly over q, and y≤x. The coefficient G and the offsets u+b_i meet Maynard's logarithmic and linear bounds uniformly. All imposed s_t are smaller than the actual numbers, so unwanted positions are genuinely composite. This gives an actual consecutive m-prime string in each of the distinct reduced classes ±1 mod 2q within every one of those intervals. One does not require the same prime positions or CRT data for the different moduli.

## Apply the two strings

A run whose hull contains both strings cannot have nonzero residue because one string supplies a zero cell in row d. If the run is zero, its preceding row is constant in its supporting hull; the zero patch over the first string pins that constant to zero. Repeating this to row zero forces the entire prime hull into one residue class mod 2q, contrary to the second string. For d=0 the same implication holds without propagation. Thus the run's hull ends within the stated interval. The Brun–Titchmarsh upper bound on the number of primes in that interval gives the claimed bound on its number of cells with one constant independent of q.

This complements the [very short runs on typical starts for larger adaptive moduli](https://github.com/eliottcassidy2000/math/blob/58ce88803a2cdec19923ac3db6775edb88d0ad9f/research/gilbreath_adaptive_modular_run_depth_dependent_three_at_row_zero_20261215.md), which has a different range and a better length but discards starts. It also shows precisely why simply taking d to grow is not justified: Maynard’s stated short-interval result fixes m, and the prime-cover tuple and CRT bill depend on k(m). There is no Cramér-scale gap estimate or prime-2 wall conclusion.
