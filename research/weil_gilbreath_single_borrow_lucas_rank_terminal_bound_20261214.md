# Every marked terminal step costs at most one rank after a shared column cut

Combine [Shannon's one-pulse-per-step representation](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md) with [Parmenides's endpoint-phase rank witness](https://github.com/eliottcassidy2000/abstract-structures/blob/229cf13bda56347724d8f74ba0a8c3357c188b3a/abstract-concepts/gilbreath-phase-adapted-prime-label-rank-bound.md). Instead of charging rank two for every moving Lucas column, pick a common no-switch strip for **all** the pulse shifts. The resulting bound is one rank per pulse on the retained rectangle, and at most one extra rank for each omitted column when it is restored.

Use n for the prefix's number of top half-gaps, r for the maximum number of right deletions, and H for the allowed odd sibling toll. If a wall path has these budgets, Shannon's representation writes the prime labels b_i through index n−r−1 as the XOR of at most r+H+1 terms

    1[j is a binary submask of n−e−i],   1≤e≤r+1.

Let B>r be dyadic and let n=B V+t with 0≤t<B. Take the label rectangle b_(t+Bx+y) with 0≤x,y<B. If n≥B², the subrectangle of columns 0≤y≤B−r−1 lies within the available label range because its last index is t+B²−r−1≤n−r−1. On that subrectangle every e experiences the same borrow:

    n−e−(t+Bx+y) = B(V−x−1) + (B−e−y),   0≤B−e−y<B.

For dyadic B, the submask test is the product of one high-bit row function and one low-bit column function. Each pulse has rank at most one over F₂. Thus the retained B×(B−r) matrix A has rank at most r+H+1. The entire rectangle, even if its final r columns go beyond the pulse-read range, has rank at most **H+2r+1** after restoring those r columns. No read of any prime labels near the endpoint is required: the adapted rectangle is inside the first B(B+1) labels for every endpoint.

If R_B is the least full-rectangle rank over the B starting phases, every path to one of the r+1 newest gaps at every n≥B² pays at least

    R_B−2r−1

odd siblings. A direct rank audit of the retained columns can only improve the bound. The previously checked all-phase ranks of 1,021 (B=1,024) and 2,045 (B=2,048) already give:

| Earliest gap index | Newest gaps retained as targets | Toll lower bound |
|---:|---:|---:|
| 1,048,576 | 32 | 958 |
| 4,194,304 | 32 | 1,982 |
| 4,194,304 | 256 | 1,534 |
| 4,194,304 | 512 | 1,022 |

The lost rank is paid once for the entire strip, not once per pulse. Compared with the [shared strip for periodic-piece templates](https://github.com/eliottcassidy2000/abstract-structures/blob/2337c5a1ec47989e106467d9a58bd2cc333b4273/cards/marked-ray-escape/gilbreath-terminal-rank-shared-borrow-stripe.md), the retarded-pulse basis has one Lucas factor instead of a sum of two cutoff terms. This gives a different tradeoff from short-prefix [support-union](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md#two-ways-to-read-the-same-columns) and [support antichain](https://github.com/eliottcassidy2000/math/blob/02b638c6af2a6633cc8c27aaa0c1aec9e0e802de/research/gilbreath_terminal_lucas_antichain_permanent_budget_20261214.md) witnesses. This excludes bounded-height terminal origins; it does not bound the actual wall from unbounded heights or from the moving middle. In particular it does not sidestep [the parity-only barrier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/odd-pascal-rays-and-the-twin-prime-barrier.md).
