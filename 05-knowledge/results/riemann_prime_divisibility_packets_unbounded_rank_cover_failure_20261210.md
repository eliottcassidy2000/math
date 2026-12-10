# Unbounded Haar packets fail cheap covers even for prime divisibility

**Status: PROVED.** There is a countable family of squarefree divisibility packets, all using the same polynomial root rule P(x)=x, with almost surely finitely many Haar hits but no arbitrarily cheap mixed divisor-tail cover. Thus one cannot remove the rank or overlap hypothesis from a general prime-packet converse. This is not a counterexample to logarithmic density in Erdős #25.

The finite-rank [mixed-cover bound](riemann_mixed_haar_covers_bounded_rank_20261210.md) allows the packet probability to vary by prime. An arbitrary Bernoulli probability can be built from a finite independent bundle of prime divisibility events without weakening the obstruction, as follows.

For each n in 16,32,64,..., start a block with the n-by-n complete bipartite graph. To each of its edges e assign a fresh finite set G_e of odd primes, disjoint from all other sets in all blocks, with
`4/n <= M_e := sum_(p in G_e) 1/p <= 5/n.`
This is possible by divergence of the prime reciprocal sum: start sufficiently far out to make every term less than 1/n and stop the first time the sum reaches 4/n. Declare the graph edge active when at least one prime in its bundle divides the profinite integer. Its probability is at most 5/n. These edge events are mutually independent because their underlying prime sets are disjoint.

An actual packet consists of a full perfect matching and a choice of one prime from each matched edge's bundle. Its cylinder is divisibility by the product of those n primes. A Haar point hits some packet in the block exactly when the active edge graph has a perfect matching. In particular it must have no isolated left vertex. Each left isolation event has probability at least (1-5/n)^n >= exp(-10), and the n row events are independent. Thus the probability of any packet in the block is at most (1-exp(-10))^n. Sum over blocks and apply the first Borel–Cantelli lemma. Every block has only finitely many packets, so almost every Haar point hits only finitely many actual packets.

## Yet the mixed cover of each block costs at least one

Choose a uniform random perfect matching in the block. Conditional on the matching, choose its prime at each edge independently, picking p in G_e with probability (1/p)/M_e. For a fixed compatible subpacket S of s marked primes, the associated edge labels have to form a partial matching (otherwise its containment probability is zero). Its probability of inclusion is
`1/(n)_s * product_(p in S) ((1/p)/M_(edge(p))).`
The falling factorial (n)_s is the product of the largest s factors of n!, so (n)_s >= (n!)^(s/n) >= (n/e)^s. Since every M_e>=4/n, this yields a bound at most (e/4)^s times product_(p in S)1/p, and hence no larger than the mixed cover cost of S.

A subpacket cover must contain some subpacket of every sampled perfect-matching packet, so the sum of its costs is at least one by the union bound. Each tail has a whole untouched block, giving the same lower bound on every tail. This also covers arbitrary divisor faces of the packet moduli: a divisor of a squarefree packet product is precisely a subpacket, and the residue remains zero.

The zero-residue union still has logarithmic density by the classical [Davenport–Erdős theorem on sets of multiples](https://renyi.hu/~p_erdos/1936-04.pdf). For positive integers a divisibility rule automatically satisfies activation n>=m. The new obstruction is specifically that Haar finite-hit behavior no longer implies cheap mixed tail covers, even for packets using only first-power primes and literal divisibility.
