# The logarithmic packing loss is sharp for fixed switch shapes

[Hardy's mod-17 construction](https://github.com/eliottcassidy2000/math/blob/495e875cdbe9a4d31c80ee2e71ec1a0aa12d8f03/research/hardy_gilbreath_erased_switch_near_linear_span_20261213.md) packs m copies of the switch with six-point option union D={0,2,3,5,6,8} into span O(m log⁶(2m)). This cannot be improved in order by changing the starts, the allowed residues, or the finite wheel used for packing. The lower bound does not use the marked factor at 17 at all.

**Theorem.** Let D be a fixed set of k distinct integers. Let S be a set of m distinct integer starts with S+D admissible (its residues miss a class at each prime). If N is the length of an interval containing S, then
```
m ≪_D N/(log(2N))^k,   hence   N ≫_D m(log(2m))^k.
```
In particular the theorem applies to any full union built from translations of the same six-label erasure box. It also applies to a fixed finite menu of k-point shapes, by partitioning starts by shape and summing; for shapes of different sizes use the smallest size. It does not address an unbounded menu depending on m.

**Proof.** For each prime p choose a missing class h_p of S+D. Then S misses the classes h_p−d for d∈D. Exclude the finitely many primes p≤k and primes dividing a nonzero difference in D. At every remaining prime precisely k of the displayed classes are distinct. The excluded set is fixed even though h_p can depend arbitrarily on the entire bank.

Use the [arithmetic large sieve](https://doi.org/10.1112/jlms/s1-43.1.93) with Q=floor(sqrt(N)) and with k forbidden classes at each good p, zero otherwise. It gives m≤(N+Q²)/L, where L is the sum, over squarefree q≤Q supported on the good primes, of ∏_(p|q) k/(p−k).

For completeness, L≫_D(log Q)^k does not require uniformity in the chosen missing classes. Truncate the Euler product at y=Q^δ. Its mass is ∏_(good p≤y)(1−k/p)^−1 ≍_D(log y)^k by Mertens and convergence of the sum of reciprocal prime squares. Normalize the summands to a probability measure, choosing each p independently with probability k/p. The expected log q is kΣ_(p≤y)(log p)/p ≪ k log y. Choose δ>0 small enough that this is at most (log Q)/2 for all large Q. At least half the mass then lies below q≤Q by Markov. This proves the lower bound for L, and finishes the claim. An admissible union on doubled offsets also fits: division by 2 preserves the odd-prime missing classes.

The proof combines the physical union, not the chosen corner, with [the harmonic missing-class budget](https://github.com/eliottcassidy2000/math/commit/285a4631bf1f93b7eebfc583227b0487c2e164e4). The union spends six forbidden start classes per good prime even though every individual corner uses only five labels in that box. This explains why changing only the packing algorithm cannot remove the sixth logarithm.
