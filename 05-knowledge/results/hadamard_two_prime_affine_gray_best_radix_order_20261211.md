# Optimally ordering two-prime squarefree Gray clocks

Let p and q be distinct primes. The inventory has a copies of radix p, b copies of q, and m copies of pq, giving period P. Among all orders of this inventory and all group-affine recoders, the exact minimum total Hamming cost is P if a=0 or b=0, and otherwise

    P + min(p^a, q^b).

In the nontrivial case the physical order is a pure block of one prime, then every shared digit, then the other pure block. Put the pure block with the smaller product last. The result extends the [fixed-order matching](https://github.com/eliottcassidy2000/math/blob/24c1e75b7e90e04a6672c5f07a3d01f5aa4d0113/05-knowledge/results/riemann_affine_gray_composite_squarefree_two_prime_matching_20261211.md) and [earliest-overlap rule](https://github.com/eliottcassidy2000/math/commit/6b4c12668cd65b446a94d1ac784fb855d96012dc) by optimizing over the clock architecture as well as its coding.

Proof: Assume p first occurs before q or at the same address. Every q-interval then lies where both rails are active. Under the support-compressed normal form at most m q-intervals can match a p-interval, so at least b whole q-intervals pay one excess edit per tick. The q-interval masses are weakly decreasing: the first tick block at any nonterminal index has weight P/N_(j−1)−P/N_j, at least the weight P/N_j of all later ticks, since its radix is at least two. In particular the lightest b q-intervals are the last b. Their combined mass is P/N_(j−1), with j the address starting the last b q-intervals; that suffix contains at least b multiples of q, so its product is at least q^b. Reverse roles when q appears strictly before p to get p^a. This is a lower bound on every affine recoder, since compression never increases cost.

For the order [p repeated a, pq repeated m, q repeated b], cost P+q^b is realized by matching each shared phase to itself on both rails. The two rails are both active on the final pure q block, but agree on a physical output throughout the shared block. The opposite order attains P+p^a. When a or b is zero, putting all pure digits before shared digits gives a divisibility chain and hence an affine Gray code of cost P.

The equality proof also shows that in any optimal compressed layout whose first active rail is p, the suffix beginning at the b-th q-interval from the end must consist exactly of b pure q digits. Otherwise its product is strictly greater than q^b. Hence if p^a≠q^b (automatic here), the direction of the terminal pure block is forced. The lower bound makes no claim of uniqueness of the rest of the order.

Example: ordering (2,3,6) as (3,6,2) turns the fixed-order 42-edit minimum into the inventory optimum 38, on a 36-tick clock. For (3,5,15), order (5,15,3) gives 228 instead of 240, on a 225-tick clock. The linear code never reaches the one-edit-per-tick nonlinear optimum when both pure types are present.

Replay: `03-artifacts/scripts/hadamard_two_prime_affine_gray_best_order_replay_20261211.js` checks all radices words through eight digits on five prime pairs (820 inventories).
