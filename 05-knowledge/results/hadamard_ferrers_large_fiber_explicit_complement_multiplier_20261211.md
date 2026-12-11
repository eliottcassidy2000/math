# One explicit multiplier gives sqrt(n) distinct strong starts in a fixed-response fiber

Euler's carry-free reversible-factor family uses k independent blocks, with digit positions spaced by 4^j in block j, choosing 1011 or 1101 in each. Multiply the binary polynomials. The mixed-radix digit positions are unique, so this gives 2^k distinct odd words z of length l=4^k. Their reversals Q=rev_l(z) have zQ=K independent of the choices. The earlier separation arguments choose low bits of a common multiplier by successive pairwise refinements. Here no refinement is necessary.

Take m=2l+5, M=2^m, and the *single explicit multiplier* λ=M−1. For each z use the two-mark [inverse construction](https://github.com/eliottcassidy2000/math/blob/65e6584b10aa9e20516f2a0bed9f8e1fee31004a/05-knowledge/results/hadamard_ferrers_two_clone_inverse_reversal_product_20261211.md) with left read λQ, V=z, and middle word z. Each has J=2^l λK, E=λK and G=B−2J=K, so all three responses agree. The one-mark suffix read is U=(2^(l+1)−1)z−1, and the starting count is

    H=2A+D(λQ)+G0(U)−1.

**All starts are strictly decreasing as Q increases.** To prove this, define ρ(x)=sum of the bits b_j(x) 2^(−j−1), the binary radical inverse. The exact complement identity for odd Q<2^m is

    ρ((2^m−1)Q)=(1−2^(−m))(3/2−ρ(Q)).

Indeed (2^m−1)Q=(Q−1)2^m+(2^m−Q); the latter m-bit chunk is the bitwise complement of Q−1. Also ρ(Q−1)=ρ(Q)−1/2 since Q is odd. Here Qρ(Q)=zQ/2^l=K/2^l is constant, so

    (λQ)ρ(λQ)=λ(1−2^(−m))(3Q/2−K/2^l).

The remaining terms cannot mask that exact ordering. To see this from the binary recurrence, D(x)=1−sum_{i>j} b_i b_j 2^(i−j−1)−the number of adjacent 11 pairs. The sum over i≤j in xρ(x) is at most the bit length, as is the adjacency correction. Thus |D(x)−(1−xρ(x))|≤bitlen(x). For the suffix, 1≤G0(U)≤U+1<2^(2l+1); the lower bound follows from its recurrence and the upper bound from D≤1. The leading difference for two distinct odd Q is at least 3λ(1−2^(−m)), bigger than 2(m+l)+2^(2l+1) for l≥4. In particular, the starts are distinct with no search for λ.

Every witness has the same order m+3l+3=5l+8: the prefix λQ has length m+l, the middle word has length l, and the suffix z−1 has length l. Add two marks and the apex. The word starts L and ends R, so these are strong via the spine's Hamiltonian cycle through the apex. No neutral padding needed. Taking the largest power l=4^k with 5l+8≤n proves multiplicity Ω(√n) for a single response triple with at most n vertices. This statement concerns fixed two-clone responses, not prescribed Chan–Pak totals.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/ccececbc0aee73e7ddffc3d509362f53401a075c/03-artifacts/scripts/hadamard_ferrers_linear_complement_multiplier_replay_20261211.cjs): 62 witnesses from k=1 through 5, with l up to 1024; checks the complement identity, equal response, same order and strict height order.
