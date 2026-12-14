# The binary right-edge budget tends to infinity on the genuine prime tape

In the [suffix-mass cap criterion](https://github.com/eliottcassidy2000/math/blob/f9709104ff4ac250a0115092011b2add5dc82baf/research/gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md), an interior driver congruent to 2 mod 4 pays two units. The total number of those drivers **tends to infinity with depth**, not just along a subsequence. The proof uses binary addresses and [Shiu's theorem on arbitrarily long strings of consecutive primes in each reduced residue class](https://academic.oup.com/jlms/article-abstract/61/2/359/870705). It provides no rate that can dominate the growing next-prime gap, and no local tail-by-tail comparison to particular drivers.

## Sparse reversed Newton prefixes force an eventually monochromatic dyadic class

Let b_0,b_1,... be an arbitrary binary word. For a prefix ending at index N, set

    c_{N,k} = Σ_{j=0}^k binom(k,j) b_{N−j}  (mod 2),   0<=k<=N.

On every finite prefix the Pascal transform is its own inverse modulo 2, so

    b_i = XOR_{0<=k<=N−i, c_{N,k}=1} [ k is a binary submask of N−i ].

Suppose infinitely many prefixes have at most K paid indices. Pass to a subsequence on which their number is fixed at J<=K, order their support indices k_{N,1},...,k_{N,J}, and then pass to a diagonal subsequence on which N and every support index have stabilized at every fixed binary precision. Write α and κ_1,...,κ_J for the resulting 2-adic limits.

Split the limiting support addresses into finite masks (ordinary nonnegative integers κ_j) and infinite masks (infinitely many one bits). Choose s such that all finite masks fit below bit s and the sum, over the infinite masks, of 2^(−popcount(κ_j mod 2^s)) is less than 1. A submask requirement for any one infinite mask can hold on only that fraction of the residues i modulo 2^s, because subtraction from α permutes those residues. Pick a residue i≡a mod 2^s outside their union. For each fixed i in this class all the infinite-mask contributions vanish eventually: their stabilized low bits alone forbid the submask.

Now compare any two fixed indices i,i' in the selected class, subject only to i,i'>α if α is an ordinary nonnegative integer. Choose R>=s bigger than both addresses in bit size with this property: subtracting either i or i' from N crosses the bit-R boundary in the same way for all sufficiently late members of the subsequence. If α is a nonnegative integer, choose R large enough to have N mod 2^R=α<i,i', so both borrow. Otherwise α mod 2^R is unbounded as R grows, and we take it at least max(i,i'), so neither borrows. Therefore N−i and N−i' agree in all bits at or above R, and they agree below s because i≡i' mod 2^s. Each finite-mask moving address has zeros between s and R−1 for all sufficiently late members of the subsequence. Its contribution is consequently the same at i and i'. All terms match, so the original word b is constant on the selected residue progression apart from its discarded initial segment.

In particular, an infinite word that has arbitrarily long constant blocks of **both** bits cannot have bounded reversed Newton weight on any infinite subsequence: either type of sufficiently late block longer than the modulus must hit that fixed progression. (Arbitrarily late blocks of both types follow from the same hypothesis, since one type elsewhere forbids an infinite constant tail.)

## Apply the lemma to exact absolute differences

Write the odd primes as q_0=3,q_1=5,..., and b_i=(q_i−1)/2 mod 2. After freezing primes through q_N, the interior right-edge drivers for the next launch are the rightmost cells of the half-gap difference triangle, multiplied by 2. At interior row t (zero based), their half-parity equals c_{N,t+1}: the top half-gaps are already first differences of the prime labels, and absolute difference modulo two is ordinary difference. This identifies the complete interior bank with c_{N,1},...,c_{N,N}. Dropping c_{N,0} changes the weight by at most one.

Shiu supplies arbitrary constant blocks in both classes 1 and 3 mod 4. The sparse reversed Newton lemma therefore gives

    #{interior right-edge drivers A with A≡2 mod 4}  -> infinity.

In particular the binary lower bound for the total driver mass, and hence the actual total mass itself, diverge. Removing a fixed number of early drivers still leaves a diverging mass. This does not prove the suffix-dominance inequality or control a moving gap bound: a cap that tends to infinity without a rate may still be too small for a growing gap.

Three archive moves: [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) pins the digits of moving addresses; [sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/sparse-exception-charging) removes the infinite-mask residue classes by their summable union across a finite bank; [fixed-fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) compares the same selected progression on both sides of the borrow test.
