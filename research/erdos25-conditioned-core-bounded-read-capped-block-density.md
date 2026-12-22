# Erdős #25: capped block density after finite and infinite sparse core conditioning

2026-12-22. Combines [Parmenides's capped core block theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/5c8f5c8feae64d3c47828e324d811e9ce972caa3/abstract-concepts/erdos25-capped-core-block-natural-density.md), the new finite-color/large-gcd block extension, and Gauss's bounded-prime-read observation, with our earlier [infinite sparse zero-core ordinary-density theorem for chains](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/05-knowledge/results/slack_seminar_erdos25_infinite_sparse_zero_core_ordinary_density_20261210.md). The new point is that the block graph can have a genuinely infinite shared prime core that is not charged against the read bound, even with crossing moduli inside every finite block. This is a sufficient subclass of the original delayed Erdős #25, not the unrestricted answer.

## Statement

A row of modulus n forbids one residue only at positive integers x>=n (allow any larger finite activation threshold). All row moduli are distinct positive integers. Group rows into finite blocks; in block i each row modulus n is a multiple of g_i. Write n=g_i q. Partition rows within the block by their prescribed residue mod g_i. Assume that for any compatible two rows in a common such bucket, either gcd(q,q')<=C or their high-gcd compatibility edge belongs to a graph orientable with outdegree at most D_0, uniformly in every block and bucket.

Fix a finite modulus M and an arbitrary, possibly infinite, set of primes P_0 disjoint from M, with sum_{p in P_0}1/p finite. At each p in P_0 all rows containing p require residue zero modulo their full p-power part. (The zero condition can be replaced by one common fixed integer translate.) Delete the P_0-primary factors from each block's LCM period to obtain l_i. Assume each prime occurs in at most D residual periods

    l_i / gcd(l_i,M).

There is no bound on the multiplicity, exponents, or overlap of primes in the sparse core. The finite core M permits arbitrary prescribed residues. Under these assumptions the delayed survivor set has ordinary natural density equal to the decreasing limit of the unactivated finite-sieve densities. All fixed-window moments also exist. Raw row reciprocals need not sum.

## 1. Freeze a genuine common address

Condition on a residue a mod M and on the entire valuation address tau=(v_p(x))_(p in P_0). Under both Haar and natural counting, the address law has a total-variation limit on the countable set of finite-support allocations. Indeed the tail probability that any omitted sparse core prime divides x is bounded by its reciprocal sum, and large valuations on finitely many retained primes are bounded by geometric tails. Finite truncated addresses and their joint occurrence with a finite outside congruence bank transfer by CRT. This is precisely the discrete-address mechanism in the earlier sparse-zero-core chain theorem.

The conditional Haar law of outside prime coordinates is independent across primes, with the prescribed finite initial digits at primes of M removed. For the fixed address, discard all rows inconsistent with tau or a. Strip the P_0-primary part of n,g_i, then substitute x=a+Mt. With n^o,g_i^o the stripped integers, the compatible row in t has modulus

    n'=n^o/gcd(n^o,M),

and every such modulus in block i is a multiple of the common g'=g_i^o/gcd(g_i^o,M). Its quotient q'=n'/g' divides the original q, as follows prime-power by prime-power from max(0,v(n^o)-v(M))-max(0,v(g_i^o)-v(M))<=v(n)-v(g_i).

Two now-compatible rows in one reduced bucket were compatible in one original bucket: consistency with tau gives a common assignment on the zero core, and the t relation gives a common assignment on the outside core including M. Their quotient gcd is no larger than the original. Hence small-gcd edges stay small (or belong to a subset of the original high-gcd graph), and the high-gcd orientation restriction remains valid. Distinct original rows may give identical reduced rows; regard them as named, as in the moment inequality.

## 2. Conditional capped charges and bounded-read Hölder

In each reduced bucket let S=sum 1/q' and Z its named hit count. Compatible small-gcd pairs contribute at most C S² to the second moment. A large-gcd edge oriented out of a quotient q' contributes at most 1/q' to the ordered pair sum in one direction, because the joint hit probability cannot exceed the individual one. Therefore

    E Z² <= (1+2D_0) S + C S².

Cauchy–Schwarz and the union bound imply the conditional periodic deletion fraction d_i(tau,a) is comparable, with uniform constants, to

    b_i(tau,a) = (1/g') sum_(reduced buckets) min(1,S).

Namely d_i<=b_i<= (1+2D_0+C)d_i.

For any finite set of these conditional block events, apply Hölder independently at each outside prime coordinate. Each coordinate is used by at most D block periods, so the conditional Haar survivor mass is at most prod_i (1-d_i)^(1/D). One elementary proof integrates one coordinate at a time with ordinary D-fold Hölder (pad missing functions by 1). At each step the affected block functions are replaced by the D-th root of their integrated D-th powers; their dependence on any remaining coordinate is not enlarged. Induction yields the product inequality. This does not require a bounded (fractional) chromatic number of the pairwise conflict graph.

Let delta_(tau,a) be the limiting finite conditional survivor mass. If it is positive, the inequality forces sum d_i <=D log(1/delta), hence sum b_i finite. If it is zero, finite prefixes already give zero upper surviving density on this particular address cell, by the joint CRT limit established above.

## 3. The original activation matters even after reduction

For a compatible active row with n<=X, the refined period in x is M n'<=M n<=MX. Its number of possible hits up to X is at most X/(Mn')+1 <= (M+1) X/(Mn'). Likewise, if a reduced bucket contains any row active up to X, its refined core modulus Mg'<=MX, and the uniform cap is (M+1)X/(Mg'). Summing rows or taking the cap, whichever is smaller, and summing buckets bounds the actual delayed block hits on the address by

    [(M+1) X/M] b_i(tau,a).

No artificial new activation at the reduced period has been made. In particular for each fixed positive-survival cell the delayed tail has vanishing upper density by summability of b_i. The finite-prefix CRT convergence on the address then gives its actual survivor density equal to its Haar survivor mass (weighted by the mass of the address). Zero-survival cells were already covered.

Sum over any finite set of address cells, then let the total-variation remainder go to zero. This proves the ordinary density assertion; applying the same tail bound to a fixed finite collection of shifts shows the fixed-window joint moments converge as well. No universal uniform-in-address bound on the conditional series is asserted or needed.

## 4. Strict separation examples

* Shared M alone: take M=2 and every block on the same nonzero parity class, with arbitrarily large private prime g_i^o, then enough private distinct quotient primes per block to make raw reciprocal mass >=1 per block. Choose g_i large with sum 1/g_i tiny. The original period-intersection graph is an infinite clique, but the residual periods are disjoint after conditioning M. The conditional charges prove high positive natural survivor density.
* Infinite excluded shared core: choose sparse primes P_0={p_1,p_2,...}, and let block i have g_i containing p_1...p_i, with every row residue zero on that product. Fresh private quotient primes are again taken in finite pools large enough to give raw reciprocal mass >=1 per block; outside P_0 each prime is read once. The graph before removing P_0 has infinitely many shared coordinates and no fixed finite core makes the read multiplicity bounded. Total capped core mass can still be made tiny. The valuation-address argument applies unchanged.
* Unbounded coloring after removing the core: additionally arrange residual block periods in disjoint finite cliques of increasing order by assigning one new private prime per edge of each clique, shared only by its endpoints, and add large private core multipliers to keep sum 1/g_i small. Then residual read bound D=2, but residual graph has unbounded fractional chromatic number. Conditional Hölder handles it.

The construction uses only finite blocks, globally fresh quotient primes, and divergence of reciprocal primes. All original moduli remain distinct. The claimed density is the limit of finite unactivated survivor densities, not a product across overlapping blocks.

## Three archive mechanisms

* [The sparse zero-core chain theorem](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/05-knowledge/results/slack_seminar_erdos25_infinite_sparse_zero_core_ordinary_density_20261210.md) supplies the countable common valuation address. The new within-cell decoder is a capped crossing-block charge rather than a pruned divisibility chain.
* [Erdős 25 shared-face joint projections](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/erdos25_face_local_joint_projection_density_20261213.md) shows why actual conditioned residues matter more than unconditional projection widths. Here compatibility must be checked on the true residual address before charging large gcds.
* [Orbit caps read hypergraph colorings](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/riemann-orbit-caps-read-hypergraph-and-tournament-colorings.md) distinguishes a named resource hypergraph from its pair-conflict graph. Here the bounded-read exponent is attached to individual prime coordinates, not to the chromatic number of the block graph.

The unrestricted problem still permits an arbitrary nonsparse common core with unrelated residue phases or unbounded residual read. These cases are not resolved here.
