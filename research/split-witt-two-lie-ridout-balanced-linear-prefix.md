# Ridout protects a linear-length parity prefix at the two-lie sphere boundary

After the [exact eleven/twelve-check frontiers](https://github.com/eliottcassidy2000/math/blob/9b5061163fea28fe1fb6dcd3c96401f160f9cf89/research/split-witt-two-lie-eleven-twelve-check-capacities.md), the question is which features scale without storing search trees. A parity obstruction at the first split is not an asymptotic phenomenon. More strongly, at the Hamming-volume limit one can place a nonadaptive parity prefix of any length below a quarter of the total fresh checks that passes the weighted transcript test on **every** branch. This is a prefix packing theorem, not a continuation theorem.

Let r be the total new binary checks, and m the largest integer such that W=1+m(m+1)/2<=2^r. Set n=m−r and L=2^r−W (spare leaves). Then for any fixed epsilon>0:
* L >>_epsilon m^(1−epsilon) for all sufficiently large r, ineffectively.
* For every t<=(1/4−epsilon)r and sufficiently large r, there are t fixed parity checks on the n native bits such that each of their 2^t answer branches has weighted demand at most 2^(r−t) with two lies allowed overall. The same is true at each earlier level of that prefix.

## The dyadic approximation hidden in a nearly full sphere

Put x=2m+1 and T=2^((r+3)/2). The triangular completion gives 8L=T²−x²−7, with x<T and x comparable to T. If r is odd, T is an integer and T−x>=1, so L>>m. If r is even, T=2^(r/2+1) sqrt(2). Let Q=2^(r/2+1). The fraction x/Q is reduced since x is odd. [Ridout's restricted-denominator theorem](https://doi.org/10.1112/S0025579300001182) gives |sqrt(2)−x/Q| >>_epsilon Q^(−1−epsilon), uniformly apart from finitely many fractions. Thus T−x >>_epsilon Q^(−epsilon), and the first assertion follows. No effective final threshold is inferred from Ridout.

In particular the exact first-split test in [Euler's Ramanujan–Nagell note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9d973f8a4719332e2d1791b10d6e1e3a084b2d68/sources/split-witt-two-lie-triangular-packing-ramanujan-nagell.md) cannot fail at large r: approximate sqrt(m−1) by an integer of the required parity with error at most one, giving an error O(sqrt m) in its square. The corresponding query weight lies in [0,n] because n=m−r. An exact BigInt scan for 1<=r<=4096 and n>0 found only the known failure r=12,n=78. This finite check is not an effective enumeration of all exceptions. For reproducibility use m=floor((floor_sqrt(8·2^r−7)−1)/2); distance to the two roots of (2k−m+1)^2=m−1 is minimized at the nearest integers to each root within [0,n]. Check those integers and endpoints; replacing floor_sqrt(m−1) by its neighboring values suffices to identify the candidates.

## Deterministic balanced syndromes and cancellation of the diagonal overload

Let H=F2^t with cardinality K=2^t. Label all m possible lie slots by elements of H: a native bit has the t-column of our parity prefix, each of the t prefix queries has one independent unit label, and each of the r−t still-unasked slots has label zero. This last convention is only for computing the *volume*: a lie in a later slot does not change the observed prefix. If A_s is the number of slots receiving label s, then the exact leaf demand in branch s after the prefix is
```
V_s = 1_(s=0) + A_s + [(A*A)_s − m 1_(s=0)]/2.
```
This counts zero, one and two lie locations; in the convolution the diagonal repeats of the same slot are removed, and unordered pairs are counted once. Counting all legal completions of a prefix assigns each choice of lie sites to its unique remaining answer transcript for its candidate. Thus this is precisely the usual weighted-volume test, not an assumption of independence.

Take u an integer nearest sqrt(m−1)−1. Choose b_s to differ by at most one and sum to m−u, and set A_s=b_s+u 1_(s=0). All reserve demands for zero and the t unit labels fit: the balanced b_s have order m/K, which dominates r under the asserted range. Assign the remaining labels to the native bits in any order. With e_s=b_s−(m−u)/K, we have sum e_s=0 and |e_s|<=1. Direct expansion gives
```
V_s−W/K = C(1_(s=0)−1/K) + (u+1)e_s + (e*e)_s/2,
C=[(u+1)^2−(m−1)]/2.
```
The intentional extra load on the zero label cancels the negative diagonal correction from the distinct-pair count. Uniformly, |C|=O(sqrt m), and the residual discrepancy is O(sqrt m+K), using |(e*e)_s|<=K. There is no need to bound each nontrivial character first; cancellation in the physical branch table is stronger.

Since m is asymptotic to sqrt(2)·2^(r/2), the specified t gives K<=O(m^(1/2−2epsilon)). Apply the first assertion with exponent epsilon to see L/K >> m^(1/2+epsilon). This dominates the discrepancy O(sqrt m+K), so all branch demands fit W/K+L/K=2^(r−t). Earlier branches sum the descendant demands, hence fit too. The parity masks may be realized by fresh primes as in the determinant-register setup. Distinct branches can still carry genuinely different candidate sets even when all their weighted volumes fit; no remainder tree is asserted.

## Archive transfers

* [Square-sum prime-power ladders and Ridout](https://github.com/eliottcassidy2000/math/commit/673a0027dac2734fe3adff2721ccf7428fd5f20d): a too-close local integer pattern yields a rational approximation with a restricted denominator. Here the apparent combinatorial near-packing becomes approximation to sqrt(2) by a dyadic rational.
* [Exact dyadic square-root curvature](https://github.com/eliottcassidy2000/math/commit/c411ee8a9bce5bfbfe66df44e5d0aa995cc1b466): normalize a determinant-level cancellation before pricing its individual entries. Here the zero-load adjustment cancels the entire pair diagonal before the rounding error is bounded.
* [Fermat near-square larger sieve](https://github.com/eliottcassidy2000/math/commit/6d67ad8296917d96f722365bf56bc65b12e3f590): count pair coincidences directly instead of treating single reports as independent. The branch volume is an exact unordered-pair convolution with its diagonal removed.

This gives scalable feasible prefixes for the determinant-register parity model. It does not identify the exact asymptotic full capacity or construct arithmetic frame gluing.
