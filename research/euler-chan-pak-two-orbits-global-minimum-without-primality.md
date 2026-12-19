# The absolute path minimum with two moved seven-orbits is 3,348,219

Among strong tournaments with an order-seven automorphism moving at least two seven-orbits, the minimum Hamilton-path count is **3,348,219**. This drops the prime-cofactor condition from the [two-moved-orbit prime threshold](https://github.com/eliottcassidy2000/math/blob/a0e0fbb30ca593d30c303e7f3a1a4ee8d104f74e/research/chan-pak-sevenfold-two-moving-orbits-global-threshold.md). The minimum is attained by two interval skew seven-tournaments and a singleton, with the three blocks oriented cyclically and all cross joins uniform. It is a different geometry from the prime-cofactor witnesses.

If some two moved orbits have a nonconstant cross mask, their induced strong tournament already has at least [4,698,337 paths](https://github.com/eliottcassidy2000/math/blob/02be6c345c68690dc1229b1bd7a22db6d1758be7/research/euler-chan-pak-two-rotating-orbits-exact-threshold.md). Insertion preserves the lower bound on the full tournament.

Otherwise all pairs of moved orbits are uniformly joined. Choose A→B between two of them. Strong connectivity gives a shortest directed path from the set B to the set A, with all interior vertices outside A and B and at least one interior vertex. Let W be that interior sequence. Its first vertex is beaten by all of B and the last beats all of A: a fixed vertex attaches uniformly to a moving orbit, and a vertex in any other moving orbit does too by hypothesis. Keep W intact as one directed run for counting a subset of paths on the induced board A∪B∪W.

* W first or last gives 2H(A)H(B) paths, with A before B in both cases.
* With W internal, use A_pre, B_pre, W, A_post, B_post, with B_pre and A_post nonempty. Each orbit can occupy either one nonempty run or two nonempty ordered runs. The respective counts are H(A), H(B) for one run and 1638 for two, for either cyclic skew type (the [two-run table](https://github.com/eliottcassidy2000/math/blob/74e7574a196e066898e3178cda69bece11eb5af1/research/chan-pak-sevenfold-nonrigid-frontier-five-primes.md)). Therefore this gives (H(A)+1638)(H(B)+1638) more paths.

The three choices of W position do not overlap; each path's A/B run split is unique. Inserting unused vertices preserves distinct paths by restriction. Since each H is at least 175, the result is at least 2·175²+(175+1638)²=3,348,219. In the displayed singleton construction these cases exhaust all paths, because deleting the singleton splits a path into at most two A-then-B runs. The two independent rotations of its uniformly joined seven-blocks force divisibility by 49, as required.

This is an attained count, not a classification of all minimizers and not a prime-coverage result.
