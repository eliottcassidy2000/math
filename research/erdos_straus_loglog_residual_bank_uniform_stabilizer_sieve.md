# A uniform growing bank for near-quarter Erdős–Straus denominators

**Partial for [Erdős #242](https://www.erdosproblems.com/242).** Let L=log log X and let 1≤r≤L be integer. For primes p in [X,2X] with p≡1 mod 4, try the r first denominators

    x_i=(p+4i−1)/4,  1≤i≤r.

The exceptional count, for failure of all these prescribed rows, is at most

    X exp(−(1+r/2)L + r² log(2eL/r) + 2(log 2)r² + O(r log(2L))) + O(X^(1/4)).

The implied constants are absolute for sufficiently large X. In particular, with r=floor(L/100), the count is O(X exp(−L²/300)), using a residual window of width at most 4r=O(log log X). For r=o(L) tending to infinity the main exponent is −L−(1/2−o(1))rL. This estimate controls the *restricted near-quarter bank*, not all first denominators or individual exceptions. It improves the localized bound of the [arbitrarily slowly growing window](https://github.com/eliottcassidy2000/math/blob/201264c587b3f4a566c15c6ecf9c958aa90074aa/research/ramanujan_erdos_straus_exact_totient_mass_and_arbitrary_window_20261214.md) at residual scale log log X; the [wider polylogarithmic band](https://github.com/eliottcassidy2000/math/commit/aed014cafa68c085ce95a124a90be5bdeb71310c) is a different regime.

## The stabilizer gives a uniform bad-factor budget

Put a_i=4i−1 and G_i=(Z/a_i Z)^×. In the [exact row test](https://github.com/eliottcassidy2000/math/commit/6284b3363e86c28df8ebc5855b882a4ea58146a1), if the row fails, the quotient set S_i of divisors of x_i excludes −1, −p, and −p^−1. These are units since p>a_i here. For H_i=Stab(S_i), the [fixed-bank proof](https://github.com/eliottcassidy2000/math/commit/be7ef5feacf2867f218b23d0827e76fe3ee3c2e0) gives

    1+2 sum_(q outside H_i) v_q(x_i) ≤ |S_i/H_i| ≤ [G_i:H_i]−1.

For the growth inequality, project to G_i/H_i and insert each centered factor interval in turn. A nontrivial direction cannot leave the resulting set invariant under its cyclic motion, since further additions would preserve that invariance and the final stabilizer is trivial. In a partially occupied cycle a surviving gap loses e places at each end under the interval [−e,e]; this gives the stated contribution 2e. The missing −1 forces a proper subgroup, so the outside density δ_i=1−|H_i|/φ(a_i) is at least 1/2. Summing outside multiplicities gives the uniform crude budget K=r², since sum_i(a_i−1)/2=r². The number of stabilizer profiles is at most the number of subsets in the separate groups, 2^(2r²).

## Uniform sieve, including the marked-prime factorial

Set w=exp(L²), z=X^(1/[10(K+6)]), and use only primes q in (w,z]. For sufficiently large X these primes exceed all a_i, their differences and 2r+3. Mark each prime q in this range that is outside H_i and divides x_i, recording its row i. The mark forces p≡−a_i mod q. A fixed prime q cannot serve two marked rows, precisely because the a_i are distinct modulo q. There are at most K marks. Their squarefree product d determines one residue class modulo 4d including p≡1 mod4.

At unmarked q, remove the 1+#{i:q mod a_i∉H_i} distinct residue classes, including 0 for primality of p. Denote their number by ν(q). Relative to the progression modulo 4d the sizes remain the same. The [Selberg upper-sieve formula](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf), Theorem 1.1, gives O(X/(d V)+z^6) for each marked tuple, where

    V=sum_(u≤z, squarefree, supported on unmarked q) prod_(q|u) ν(q)/(q−ν(q)).

Indeed the progression count has remainder at most the number of combined forbidden residues, ≤u. For two sieve indices ≤z the lcm is ≤z²; each Selberg weight is bounded by the product of q/(q−ν(q)) over its prime divisors, hence by its own index. Summing the remainders therefore costs at most z^6 with an absolute constant.

Set z_1=z^(1/[C(r+1)]) for a large enough absolute C. In the product sum supported on unmarked q≤z_1, the inclusion parameters are ν(q)/q. The mean of log u is at most (r+1) sum_(q≤z_1) (log q)/q ≤ (log z)/2 for such a C, so at least half the product weight belongs to u≤z. The log product is at least the sum of ν(q)/q over these primes. The [uniform Siegel–Walfisz theorem](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf), Corollary 11.19, applies with a_i≤4L<log w. Partial summation of its O(t/(log t)^4) error per class, summed across O(r²) classes, costs O(r²/(log w)^3). Deleting K marked primes costs at most K(r+1)/w. It follows that

    log V ≥ (1+r/2) (L−O(log(2L))).

The uniformity uses log log z_1=L−O(log(2L)) and log log w=2 log L. It does not require prime distribution in the possibly large combined progression modulo 4d.

Now sum 1/d over the marked tuples **as unordered sets of distinct labelled primes**. With A=r sum_(w<q≤z) 1/q≤2rL, that sum is at most

    sum_(k=0)^K A^k/k! ≤ (K+1) (2e rL/K)^K.

The last inequality uses monotonicity at the upper bound 2rL≥K and K!≥(K/e)^K. The factorial is not cosmetic: an ordered-tuple bound loses a factor of order log L in the allowed bank size. The total of the unweighted error terms is at most 2^(2K)(K+1)(rz)^K z^6=X^(1/10+o(1)), safely O(X^(1/4)). Inserting K=r², and counting the stabilizer profiles, gives the displayed bound. For r=floor(L/100) the leading coefficient in the negative exponent is at least 0.005−0.0001(log(200e)+2log 2)>1/300, with the remaining costs o(L²).

For p>a_i any successful row has y,z≥px_i/a_i>x_i in the standard divisor factorization, so the bound really concerns the smallest denominator. Primes p≡3 mod4 have the usual immediate residual-one construction, independent of this sieve.

**Archive analogy.** [The finite paired port bank](https://github.com/eliottcassidy2000/each-problem/blob/main/erdos-242/finite-paired-port-bank-escape.md) separates a row choice from its simultaneous arithmetic realization. Here the shift congruences play the port role; taking their unordered marked sets rather than distinct ordered descriptions saves exactly the factorial cost. This is not an arithmetic lower bound, and the theorem does not say the exponential saving is sharp.
