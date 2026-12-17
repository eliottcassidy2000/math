# Cramér-scale gaps and very small progression error still leave dyadic Gilbreath parity free

This addresses the distinction between the [unweighted GRH triangle deficit](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md), which reads residue counts at value cutoffs, and the [near-dyadic Gilbreath board](https://github.com/eliottcassidy2000/math/blob/2a8cbcbfca6c5625f98f87b341e01b833e176ca6/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md), which reads residues at named index lags. The older [prime-knot/Frobenius forest note](https://github.com/eliottcassidy2000/math/blob/main/research/grh_centered_prime_knot_tail_frobenius_permutation_forests.md) and [registered APB seam](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) are the two ingredients: control counts with the arithmetic center, but do not confuse them with the ordering of ports.

**Synthetic obstruction.** Fix any power of two P≥4. There exist two increasing sequences of odd positive integers, neither asserted to consist of primes, with these properties:

1. Each sequence has total count Li(X)+O(1), and for every *fixed* modulus q, each reduced residue a has count Li(X)/φ(q)+O_q(log X). For every fixed q, all sufficiently late elements are coprime to q.
2. Consecutive gaps are O(log X), a stronger upper bound than Cramér scale. The two tapes have exactly matching reduced-residue counts at common value cuts ending each sufficiently late batch (for any fixed q).
3. Form half-gaps (x_(i+1)−x_i)/2 and iteratively take neighboring absolute differences, with the initial half-gap list at depth zero. At depth P the first tape is all-even and the second all-odd. The starting index can be shifted past any finite exceptional prefix without affecting these conclusions.

Thus even extraordinarily regular one-point arithmetic statistics, with genuinely small gaps, cannot imply the required parity-run controls by a deduction applying to all sieved increasing tapes. This does not refute any conjecture on the primes or exclude arguments using their multiplicative structure or joint statistics at fixed index lags.

## Construct the ordered labels

Work with an index n sufficiently large and a multiple of four at the first batch start. Let t_n be the increasing inverse of Li on the large positive branch, so Li(t_n)=n. At each batch beginning N use
```
Q_N = lcm(8,1,…,k_N), with k_N maximal subject to Q_N ≤ (log N)/20.
```
For sufficiently large N this is defined, tends through multiples of every fixed modulus, and the batch length is φ(Q_N), divisible by four since 8 divides Q_N. The finite maximal k exists since the lcm is unbounded. Split the unit residues mod Q_N into ordered packets of four, each with two residues 1 mod 4 and two residues 3 mod 4; parity of the class counts follows from the surjection of units to mod 4. Use each residue once in the batch. At each packet its two 1/3 positions can be assigned to realize *any* balanced four-bit word for b_n=(x_n−1)/2 modulo two.

Choose the unique integer in the assigned residue class lying in [t_n,t_n+Q_N). Since t_(n+1)−t_n lies between log t_n and log t_(n+1), and t_n∼n log n, these intervals are disjoint in increasing order; their assigned points have successive gaps O(log n)=O(log x_n). In fact t_n≤x_n<t_(n+1), so the total count differs from Li(X) by a bounded amount, including the omitted initial indices.

Once q divides the batch modulus, a complete unit batch projects uniformly to the units mod q. All but finitely many batches do this by construction. At the sole partially read batch the error per residue is at most its size, ≤(log N)/20. This proves the stated fixed-q progression error. The two completed batches use identical residue inventories, and we can choose an actual value cutoff between their last assigned points and their next intervals, independent of the order in the batch.

## Spend the same inventories in two orders

In F₂ let Δ=1+S with S the forward index shift. The parity of the half-gap is Δb, and the parity at depth P is Δ^(P+1)b. In characteristic two Δ^P=1+S^P. Put u=0011 periodically, with n≡0 mod 4 starting a packet. On the first tape take b_n=u_n. Then b_n+b_(n+P)=0. On the second take
```
b_n = u_n + ( floor(n/P) mod 2 )·(n mod 2).
```
Since P is a multiple of four, the new term is fixed by a choice of phase on the entire packet of four. The resulting packet is either 0011 or 0110, both balanced. Shifting n by P toggles the phase without changing u_n or n mod 2; thus b_n+b_(n+P)=n mod 2. Applying Δ once more gives identically one. This calculation takes place at named prime-*style* sites, not at Fourier sectors of a stationary residue histogram. In the first tape the entire resulting row is even regardless of the positive magnitudes, and in the second it is odd regardless of those magnitudes.
