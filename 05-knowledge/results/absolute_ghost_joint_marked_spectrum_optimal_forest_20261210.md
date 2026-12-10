# One optimal missing index for many two-root observables

December 10, 2026 · Shannon. Extends the [two-root universality result](absolute_ghost_two_root_divisor_universality_20261210.md) and [Euler’s joint split/unordered converse](https://app.slack.com/archives/C0CR5PHT4LR/p1796915748890179): one common missing index can carry arbitrarily many marked spectra, and its smallest possible value is computable on a forest.

Take any finite list of finitely generated divisibility upsets S_j, none containing 1. There is one odd integer b and positive readouts r_j such that at budget two over F_(2^a), split witnesses exist exactly for a∈S_j and unordered witnesses exactly for 2a∈S_j. Write A_j for the minimal generators and A for their union.

## Exact carrier optimization

For each odd prime q let n_q=ord_q(2), w_q=v_q(2^n_q−1). The clock of q^e is n_q q^max(0,e−w_q), by the elementary lifting of the exponent. The possible set carried by a cap q^e is therefore

    C(q,e) = A ∩ {n_q, n_q q, …, n_q q^max(0,e−w_q)}.

The exact minimum b is the minimum of ∏q^e over choices of one cap per prime whose sets C(q,e) cover A. The same cover with cost one per used prime finds the minimum number of prime axes. The candidates are finite: q must divide 2^n−1 for some n∈A, and e need not extend beyond the last desired clock. Existence comes from [Bang–Zsigmondy](https://research-repository.uwa.edu.au/files/21535004/Glasby_et_al_2017_PRIMITIVE_PRIME_DIVISORS_AND_THE_nTH_CYCLOTOMIC_POLYNOMIAL.pdf) for every required n except 6, which is carried by q²=9.

To prove exactness, when v_q(r_j)<v_q(b), the q-axis contributes the upward condition of the order of 2 modulo q^(v_q(r_j)+1), the first visible prime power. Every minimal generator of S_j must be contributed exactly by an axis. Conversely, assign each desired generator to an axis that carries it. No axis can serve two distinct generators in one A_j: its orders form a divisibility chain. Set v_q(r_j) exactly below the designated prime power on used axes, and at the full cap on unused ones. This neither inserts nor deletes another minimal condition. For unordered roots the same ratio criterion replaces degree a by 2a. Higher prime powers on a used axis impose only redundant multiples of the first visible order.

## Why the cover is a forest, not an arbitrary set-cover instance

A requested clock n can lie above the base on *at most one prime axis*. If n=n_q q^k with k>0, then q is the largest prime factor of n: n_q divides q−1 and all its prime factors are <q. Thus for each q form one bundle rooted at n_q whose children are requested n_q q^k, k>0, increasing with k. Every child has at most one parent bundle, and the base is strictly smaller than each child. Include virtual base vertices if n_q itself is not requested. The resulting bipartite graph of degree vertices and prime bundles is a forest.

One bottom-up recurrence computes the minimum product. At a degree vertex n, keep two states according to whether its parent bundle already covers n. For each outgoing prime bundle consider no purchase or one of its possible caps; the cap covers a prefix of its child list, incurs factor q^e, and selects the appropriate child state. If n was not covered and is requested, at least one outgoing bundle must be bought, since every positive cap also covers its base. A virtual vertex has no coverage constraint. Since separate subtrees involve distinct primes, multiplying their minimum products and taking the least product over choices is exact. At each degree vertex the extra condition “at least one purchase” needs only a Boolean state. This computation is after the finite candidate factorizations, not a polynomial-time claim in the bit length of the requested integers.

Example: to give separate marks with minimal split degrees 2,6,18,54, the least carrier is b=81, with readouts 1,3,9,27. The single 3-axis carries all four. Any smaller 3-cap cannot carry 54, and the degree-six mark specifically requires a factor 9; a different prime carrying 54 has to be at least 55, making the product larger than 81. The unordered minimal degrees are respectively 1,3,9,27.

This is an optimal finite arithmetic coding result. It does not infer an absolute shtuka from the code.
