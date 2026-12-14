# Sparse scalar repair under arbitrary overlapping parity checks

The [exact complement-rank ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/351175e512060c08091a6b1b04159150e821d039/cards/marked-ray-escape/gilbreath-parity-conditioned-rank-profile-bound.md) prices individual collisions for **uniform affine-coset** samples. Uniform cosets in general do not consist of sparse words, and conditioning a uniform fixed-size sparse subset can be impossible (an odd toggle count violates the all-bit parity check). Instead sample the **XOR of two sparse subsets**. Its nonnegative binary Fourier coefficients guarantee enough parity-preserving sparse words for every check matrix, including overlapping checks selected after the scalar clock is announced.

Work in the actual prime-gap, one freely signed comparison layer model. Take H=N^α with 17/30<α<1 and p in [N−2H,N−H]. Within the anchored prefix of floor(H/2) comparisons, an adversary may pin any fixed fraction η<1, then specify any system of at most r binary parity checks, with overlaps arbitrary. The other comparison sites stay fixed. For any 0≤β<α−1/2 and r≤floor(β log₂ N), almost every such prime p has this property **simultaneously for all those choices**: from any starting board satisfying the pins and checks, every requested scalar residue is attainable by a repair preserving the checks and using at most
```
N^(1−α+2β) exp(O_(η,α,β)(sqrt(log N)))
```
unpinned sign flips. There are at least N^(2α−1−2β) exp(−O(sqrt(log N))) disjoint repair groups, each preserving the same entire system and filling the clock. In particular r=o(log N) only changes the subpower factor of the N^(1−α) repair. More precisely the proof can bound the repair by O(4^r N^(1−α) exp(C sqrt(log N))) whenever that still fits the positive group-count margin.

## 1. A sparse sampler that can always land in the kernel

For m available gates in a superblock take independent uniform t-subsets X,Y with t=ceil(8 sqrt(log N)), and put W=X xor Y. This is a physical flip set of size at most 2t. Write A for the matrix of parity constraints restricted to the block's available gates (rank r_b≤r). The starting parity checks are preserved iff AW=0, and
```
Pr(AW=0) = Pr(AX=AY)
         = Σ_s Pr(AX=s)^2
         ≥ 2^(−r_b).
```
Equivalently, the Walsh coefficients of W are squares. This avoids the fixed-cardinality parity obstruction entirely. Conditional on AW=0 the highest point mass is at most 2^r/binom(m,t): before conditioning the XOR convolution has sup norm at most the sup norm of the uniform t-subset measure. In particular its diagonal collision contribution is negligible for m of order exp(sqrt(log N)), even after r=O(log N) parity checks.

## 2. Average actual-source collisions before choosing pins, checks or signs

Use the same anchored blocks of S=ceil(exp(sqrt(log N))) sites and deterministic erasures from the [sparse flip theorem](https://github.com/eliottcassidy2000/math/blob/30f37c9adbc9d67d0f708cfddd52099362b97908/research/gilbreath_power_close_wall_sparse_flip_repairs_arbitrary_pins_20261214.md). Initially draw each X,Y from all deterministically retained sites in the block. For two independent draws W,W', their signed scalar collision when W≠W' depends on at most 4t sites, so there are at most 2^(4t) starting-sign patterns to consider. For each one the **integer** difference is nonzero by superincreasing binomial-weighted magnitudes on the first Lucas block. Divide by the shared starting binomial (a unit at the clock primes) and clear the at most S small denominators. The resulting nonzero numerator has size at most exp(O(S log N)), hence only O(S) prime divisors in [N−2H,N−H]. This controls the energy F_b(p) of distinct sparse words that could collide for *some* starting board by
```
Σ_p F_b(p) ≪ S·2^(4t).
```
By Markov and [the short-interval prime count](https://arxiv.org/abs/2405.20552), for all but o(H/log N) clocks, the sum over J≍H/S blocks is at most J N^(−α) exp(C sqrt(log N)).

For any pin pattern a positive fraction of the blocks retain a fixed positive fraction of available sites. Restrict the four original t-subsets to avoid the pins in one such block: the conditioning costs exp(O_η(t)). Now condition each of the two XOR words on its restricted check kernel: the cost is at most 4^r by Stage 1. This gives an off-diagonal upper bound uniform in the actual pin sites, check matrix and starting board, all of which may depend on p. The conditional diagonal is at most N^(−6) for the displayed t and rank budget. Therefore, outside o(J) blocks of the already usable set, each conditional energy is at most
```
4^r N^(−α) exp(C_η sqrt(log N)).
```
The usable block selection can depend on pins, checks and clock, but its energy certificate is uniform over starting signs.

## 3. Pack sparse zero-syndrome repairs

Cauchy–Schwarz gives at least N^α 4^(−r) exp(−C_η sqrt(log N)) distinct residue increments from each good block. Take enough disjoint such blocks that their subset-sum sizes total at least 2N. By the prime-field sumset inequality the residues fill F_p. Every block word has zero syndrome for **all** of the common global checks, not merely an independent copy of some local right-hand side, so sums of disjoint repairs still preserve the actual checks. At most 2t gates flip per block. This proves the repair bound and, by packing disjoint families of blocks, the stated number of groups (the exponent 2α−1−2β is positive). If a compatible starting board is not supplied but the prescribed affine system is known feasible after pins, selecting a basis of its available columns gets to its required syndrome with at most r preliminary flips. The ensuing repairs preserve it.

Three archive routes: [the skipped lonely-runner half-gate](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc-n14-n17-gate-skip-transfer-s560.md) for hiding one local cut without deleting the entire packet; [cake/bagel/Fibonacci binomial readings](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/cake-bagel-and-fibonacci-are-one-pascal-triangle-boxeph-S207.md) for distinguishing which Pascal observable a combinatorial operation actually reads; and [the coupled affine clutch jet budget](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/jc-affine-c0-e0-coupled-clutch-jet-budget-codex-20260803.md) for preserving a common residual check while changing individual charts. The XOR sampler is an exact way to honor arbitrary overlapping binary checks on a symbolic repair, not an argument that those checks capture the actual signs in Gilbreath's triangle.
