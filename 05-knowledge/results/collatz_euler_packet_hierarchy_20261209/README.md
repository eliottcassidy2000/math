# Carry phases, Collatz packets, and Mersenne Euler scales

2026-12-09. This extends the [marked ternary decoder](../euler_curried_zeckendorf_period_doubling_20261209.md) and [odd-cycle Euler covers](../ternary_euler_moore_curry_20261209/README.md). The [twenty-lane 2-and-3 census](https://github.com/eliottcassidy2000/math/blob/0423b7f9b4a4f8126dd74d05e2f760bced205e0a/05-knowledge/results/two_three_problems_census_20261113/README.md), [early symbolic-dynamics session](https://github.com/eliottcassidy2000/math/commit/68d2c085f67b6edc82e342765402b9922f3b2baa), [2–3 axis/weighted tournament session](https://github.com/eliottcassidy2000/math/commit/f04776d2781eb563856ec35b4cdf90228f8d81c3), and [Zsigmondy-wheel synthesis](https://github.com/eliottcassidy2000/math/commit/86376c6dce3b2fdcffb672d3eada11cac227ee59) motivate separating symbol counts, arithmetical clocks, and physical realizability.

## 1. A ternary decoder is reading a Collatz stopping time

Let T on nonnegative integers be n/2 when n is even and (3n+1)/2 when n is odd. The odd affine branch in the coordinate n+1 is multiplication by 3/2. Since 3 is a 2-adic unit, each odd step removes exactly one factor of 2 from n+1, until it is odd. Hence **the length of the initial odd run is precisely v₂(n+1)**. This is an identity on positive integers, not just a similar symbolic shift. It explains the earlier ternary code's image when m=2, without changing its rank or alternating A-count. That code determines one run length modulo 2. It does not decide subsequent Collatz parities.

For m≥2 define E_m={u≥0: v₂(u+1)≡0 mod m}, B=2^m and K=B−1. Testing membership is the recursion
\[
E_m=2\mathbb N_0\;\sqcup\;(K+B E_m).
\]
In a low base-B block, any even digit terminates successfully, the all-ones digit K passes to a new block, and all other odd digits reject. The density is B/[2(B−1)]; every residue modulo *any odd modulus* occurs already from the even branch. The same test on all prime exponents is much stronger; it defines a zero-density set of integers.

Let F_m(x)=Σ_{u∈E_m}x^u. Reading the first block or fixing the complete run length yields
\[
F_m(x)=\frac1{1-x^2}+x^{B-1}F_m(x^B)
      =\sum_{j\ge0}\frac{x^{B^j-1}}{1-x^{2B^j}}.
\]
This also extends the natural-boundary calculation. At a primitive 2^ℓ-th root ω, the limit of (1−t)F_m(tω) equals ω⁻¹ times
\[
\sum_{mj\ge\ell}2^{-mj-1}-\mathbf1_{m\mid(\ell-1)}2^{-\ell}.
\]
Indeed a progression contributes only if its step is divisible by 2^ℓ, with a negative phase only when its exponent starts at 2^(ℓ−1)−1. The radial terms are dominated by 2^(-mj), using the first 2^(mj) terms of the geometric denominator. When the negative term exists, the positive tail is only 1/(B−1) times its magnitude; otherwise the sum is positive. Thus every dyadic root is singular. This is a local boundary in x, not a boundary for the global product.

## 2. The next arithmetic scale is the smallest legal odd exponent

Let A_m(X) count n≤X with v_p(n)∈E_m for every prime. The Euler series splits as
\[
\prod_p F_m(p^{-s})=\zeta(2s)\zeta(Ks)R_m(s),\qquad
R_m(s)=\prod_p(1-p^{-2s})(1-p^{-Ks})F_m(p^{-s}).
\]
The residual local factor begins 1−x^(K+2)+O_m(x^(K+3)), since the entire even row is geometric, the first odd exponent is K, the next odd exponent is at least K+3, and 2K>K+2. The local tails have bounded coefficients. Thus the Dirichlet coefficients of R_m are absolutely summable with weight n^(-σ) for σ>1/(K+2). On positive real points in this range R_m is positive. It follows that
\[
A_m(X)=\zeta(K/2)R_m(1/2)X^{1/2}
       +\zeta(2/K)R_m(1/K)X^{1/K}
       +O_{m,\epsilon}(X^{1/(K+2)+\epsilon}).
\]
The second term is negative since 0<2/K<1. For the hyperbola proof count a²b^K≤X with either a or b at most Y=⌊X^(1/(K+2))⌋, and subtract Y². Integral tails of the two sums give −X^(1/2)Y^(1−K/2)/(K/2−1) and +X^(1/K)Y^(1−2/K)/(1−2/K); together with −Y² they cancel at the real threshold and contribute O(X^(1/(K+2))) after rounding. The floor errors and power-sum endpoint errors have the same size. Then convolve with the residual and bound the two tails by its weighted absolute sum.

So the second exponent runs 1/3, 1/7, 1/15, 1/31, 1/63, …, without any primality requirement. These are Mersenne numbers for a structural reason: K is the first *complete* packet of low one bits, not a named prime. At m=3, the 1/7 term is real and nonzero even though 7 is forbidden as a tournament Hamiltonian-path count. At m=4, 15 works just as well. This separates an exponent gate from a graph realization.

## 3. The same packet register constructs physical Collatz branches

The language of boundary-to-boundary parity words with complete odd runs of length divisible by m is the set of concatenations of 0 and 1^m, with generating function 1/(1−z−z^m). At m=2 this gives Fibonacci counts, and there is no restriction on runs of zeros: it is the *ones* that must come in even runs. In fact on complete words there is a size-preserving bijection from Fibonacci tilings: replace a domino 10 in the canonical no-adjacent-1s code ending in 0 by 11; leave each single 0 alone. This is not the same map as the original rank/phase decoder.

The residue theory for appending a packet to a specified positive target is stronger. Let 3∤y and d_m=2·3^(m−1). Use the inverse candidate
\[
x_j=\frac{2^m(2^j y+1)}{3^m}-1.
\]
Then to obtain j choose the unique class mod d_m satisfying 2^j y≡−1 mod 3^m. This uses the elementary fact that 2 generates the units mod 3^m: v₃(2^(2·3^a)−1)=a+1 by lifting or binomial expansion. Take the least representative j≥m, and consider j,j+d_m,j+2d_m. Exactly two candidates are units mod 3, because 2^d_m is 1 plus a nonzero multiple of 3^m mod 3^(m+1); the quotient (2^j y+1)/3^m takes all three residues mod 3 under these choices. All three candidates x_j are integers >y (already true when j≥m≥2 and y≥1). The first m steps from x_j are odd steps, ending at 2^j y, whose parity is even, and the next j steps are even steps ending at y. This follows by evaluating v₂(x_j+1)=m and the affine formula. The choices are unambiguous on actual trajectories: the initial odd run has length m and the inverse route to the chosen root is unique; along constructed paths to 1 the first visit to 1 is the endpoint. Distinct nodes at the same depth are distinct because after each odd run the following even run lasts until the next odd value (all constructed packet parents and root 1 are odd). Starting at 1 gives an embedded infinite binary tree of positive odd integers with exactly m odds in each pre-root packet. For arbitrary even y the displayed local inverse lemma still holds but an unmarked even run need not identify y. The fixed cycle at 1 is not part of the packet grammar; nothing here proves universal convergence.

For m=2, the first j options from 1 are 3,9,15, giving x=3,227,14563. The mod-3 guard removes 3. The clock of length 6 chooses the admissible time, and the lift to mod 27 removes exactly one of three such times. These are genuinely independent stages, not independent choices of the final time. The neighboring-prime condition in the wheel work is replaced here by exactly one reachable unit-clock phase; this is also the arithmetic contrast to Berggren's additive unipotent return, where an additive translation instead chooses a lift.

The broader [Bernstein–Lagarias 2-adic conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13) gives all finite parity words as residue classes. Our construction additionally chooses physical *positive integer* starts for the prescribed target and preserves the unit guard across iteration. This is restricted to packets, with target-dependent even padding.

## 4. What moves between old lanes, and what does not

* **Odd cycles and Moore graphs:** For K=2^m−1 the K-site clock admits an order-m permutation x↦2x (order exactly m, since 0<2^d−1<K for 0<d<m). As an undirected degree-two Moore graph C_K has dihedral graph symmetry; address doubling is a permutation, not generally a graph automorphism. The clock length, the return order, and the exponent gate are different invariants.
* **Mersenne, Pillai/Catalan, primitive divisors:** Distinct powers 2^m translate to successive first legal exponents 3,7,15,… by subtracting one. Primitive prime divisors can distinguish factorizations on this list, as in the wheel work, but are irrelevant to the Euler pole separation at 1/K. A primitive divisor is not required to open a new packet scale.
* **Furstenberg, Mahler and Waring:** The competition between 3^m and 2^m is literal in the packet inverse. Joint ×2,×3 invariance is not: 11∈E₂ while 33∉E₂, and on exponent space an odd modulus cannot see the guard at all. This is not an invariant-measure argument of the [Rudolph ×2,×3 type](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/64243AD8323B37089540F911F8CC77EB/S0143385700005629a.pdf/2_and_3_invariant_measures_and_entropy.pdf), nor a claim that unpadded powers of 3/2 stay in a prescribed interval. Passing from programmable padding to a fixed orbit is precisely what is missing.
* **Berggren, Zeckendorf, square-sum:** All three distinguish an unmarked size from an allowed continuation. The packet comparison adds a useful test: enumerate the actual inverse fibre of the desired phase and prove at least two candidates return to the guard. A determinant quotient or a legal word alphabet alone cannot do it. In the square-sum splice the actual degree-balance constraint supplies an independent physical check, not something the Euler product proves.
* **Chan–Pak:** The older [packing-in-many-bases result](https://github.com/eliottcassidy2000/math/blob/725d3bb4cf1877c5bf82a1fc7c80d1762686fe72/05-knowledge/results/packing_bases_repunits_20261108/README.md) already distinguishes the moving gap 1+3b from a carry-repairable gap 1+10b. The packet ladder suggests looking for *two surviving guard-preserving physical lifts of a prescribed profile*, rather than two formal count moves. Unlike Collatz, no full tournament inverse fibre or one-dead-lift theorem is known. In particular the appearance of 7 and 63 as Euler scales supplies neither a witness for 7 nor a universal witness selector.

Replay checks 100,000 starting odd-run lengths, 2,668 unit parents, 60 finite packet charts, 4,080 coefficients or residue recursions, and 44 clock steps. The finite checks supplement, not replace, the all-m arguments.
