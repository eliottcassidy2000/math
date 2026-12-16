# Pooled parity budgets for the alternating Gilbreath collar

The [alternating collar normal form](https://github.com/eliottcassidy2000/math/blob/d10d2ff436ebe7b570348b411ce8345b494e209f/research/gilbreath-alternating-collar-moment-aliases-and-sharp-raw-banks.md) gives m free binary gaps and their known weight w. Here one read is the XOR of any fixed chosen set of those gaps, not a read of every member of that set. This prices the pooled read layer, as distinguished in the [exact versus noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md). Read errors act on the returned bits, not on the underlying tape; there is no wheel veto in this model.

* If w=floor(m/2) or its complement, the exact one-lie fixed parity budget is k+r, with k=m−1 and r least such that 2^r≥k+r+1.
* For even m≥4 and weight one off the center, the same exact formula holds with k=m−2.
* For fixed w≥1 and m→∞ the budget is w log₂ m + log₂ log₂ m + O_w(1). The complement has the same budget.

For example m=8 needs 11 pooled bits at weight 4 but only 10 at weight 3. This differs from the [15 fixed raw reads](https://github.com/eliottcassidy2000/math/blob/d10d2ff436ebe7b570348b411ce8345b494e209f/research/gilbreath-alternating-collar-moment-aliases-and-sharp-raw-banks.md) and the [12 adaptive raw reads at weight 4](https://github.com/eliottcassidy2000/math/blob/fcbe6cb64f0cbdcdbac8c924aad2b0edfb3995aa/research/gilbreath-constant-weight-raw-adaptive-one-lie-optimal.md). The output-bit budgets do not charge the number of positions touched by each XOR.

## Center and first off-center shell

Write E for the even-weight subspace of F₂^m. Differences between weight-w words are exactly the vectors of even weight at most 2 min(w,m−w): for weight 2j split the support into j ones on each side and put w−j shared ones outside. A fixed linear bank A corrects one lie iff each nonzero realizable difference maps to weight ≥3.

At the center every nonzero vector of E is realizable. Thus A(E) must be a binary linear code of dimension m−1 and distance ≥3. Conversely any such code can be used after recovering E coordinates via a linear projection which is injective on E, for example deleting one physical coordinate (its parity is already known). Off-center at even m, the only unrealizable nonzero difference in E is the all-ones vector. Restricting the bank to a linear complement of that line yields a distance-three linear code of dimension m−2, and quotienting by the line makes the bound attainable. The same reductions hold for any required distance, hence also for a fixed budget of several errors and marked erasures by using distance ≥2e+s+1.

For dimension k and output length N, disjoint radius-one balls require 2^k(N+1)≤2^N. For exact attainment take r=N−k, pick N distinct nonzero columns in F₂^r including all standard basis vectors, and use their kernel as the output code. A weight-one or weight-two output cannot be in that kernel. This is the standard [Hamming parity-check construction](https://garfield.library.upenn.edu/classics1982/A1982NY35700001.pdf). The chosen encoder is a composition of linear maps, so each output really is one XOR of input coordinates. Direct enumeration over m=2 through 12 confirms minimum output distance three for these shortened codes in both families.

## Fixed sparse weight

Take F=F_(2^s) with s=ceil(log₂ m) and distinct field labels a_i for the free positions. Send the w odd field moments at exponents 1,3,…,2w−1, i.e. w·s binary linear reads before error protection. If two supports collide, their symmetric difference T has even cardinality 2j≤2w. All even-degree moments up to 2w−1 then vanish too by repeated squaring, and the degree-zero moment vanishes by evenness. The Vandermonde matrix on T with exponents 0,…,2j−1 would therefore annihilate the nonzero all-ones coefficient vector, impossible. Protect the whole binary moment vector by the shortened Hamming code above. Its length is w·s+log₂(w·s)+O(1). Conversely there are binom(m,w) possible inputs; their radius-one balls require 2^N≥binom(m,w)(N+1), giving w log₂ m+log₂ log₂ m−O_w(1). For the first nonlinear case w=2, the two moments use a and a³: the sum and cube-sum of two distinct roots determine their product and hence the roots.

This is a reconstruction law for modeled collar fibers. It says nothing about whether those free gap patterns occur consecutively in primes or about the wall starting at 2.
