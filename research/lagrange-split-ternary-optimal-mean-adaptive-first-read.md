# The 3-read minimizes the expected number of exact adaptive queries

In the split ternary height decoder with odd-prime valuations, no timing side information, and a worst-case budget of two, the first read at **3** minimizes the mean number of probes under the uniform distribution on 1,…,N, for every N. This holds even if only the interval 1,…,N is the promised input domain. Its mean tends to **3/2**, not 2.

## The terminal-order transitions

Use the [six-phase terminal order formula](https://github.com/eliottcassidy2000/math/blob/47d4829ab845683e70ea7c9fb00f1de40e82a836/research/shannon-split-ternary-terminal-group-order-cubic-law.md) and [the four globally admissible first probes](lagrange-split-ternary-adaptive-first-prime-classification.md). Every odd→even transition T→T+1 has odd order ratio M_n=2^n−1, where n≥4 occurs successively in blocks of three such transitions starting with n=4 at T=1,3,5. Every even→odd ratio is a square terminal order, always divisible by both 3 and 7. Thus for a first read of order d=2 or 3 the missed edges are isolated odd→even edges with d not dividing n. An ambiguous height is exactly an endpoint of a missed edge in the promised interval; two distinct missed edges have disjoint endpoints.

Among full blocks from n=4 through n=m, the number of detected n-blocks for d=2 is floor(m/2)−1, versus floor(m/3)−1 for d=3. The inequality holds at both ends of any partially read block, hence throughout it by interpolation of the two counts. Therefore the 3-read leaves at most as many ambiguous heights as the 7-read at every cutoff.

Now compare any other first prime, with doubling order d≥4. Count only its missed odd→even edges, ignoring any additional ambiguity from missed even→odd edges (this only makes its lower bound more favorable). Each of these odd→even edges still puts both endpoints in an ambiguous fiber, and their endpoints are disjoint. Its detected n-block count from 4 through m is floor(m/d), at most floor(m/2)−1 for m≥4 (at m=3 both are zero). The inequality again extends across a partial block. Consequently it cannot have fewer ambiguous heights than 3, even if it happens to admit a two-query solution on a short promised interval. When N=1 no query is necessary; for N≥2 any always-exact scheme must make a first query. Randomization among zero-error first probes cannot lower this mean.

For an exact count put K=floor(N/2) and write K=6q+r, 0≤r<6. The odd→even missed edges for 3 occur in three-edge runs at indices 4,5,6 modulo six (enumerate the odd→even edges starting from 1). Their number is 3q+max(0,r−3). Thus the optimum mean is
```
1 + (2/N) (3q + max(0,r−3)).
```
On each ambiguous pair a suitable second odd prime resolves it, by the existing exact decoder. In particular a globally optimal worst-case budget can also optimize every uniform finite prior, with a periodic finite-size correction and limit 3/2.
