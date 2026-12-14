# Far-prime lifts: exact joint gap law and the deletion occupancy model

The [far-prime plateau](https://github.com/eliottcassidy2000/math/commit/47c0913fc3371a93215dc008572cce80eece04e2) gives the largest new gap and its frequency. For primes a little farther out one can read **the entire ordered joint gap law**, even conditioned on the old starting phase. The law also yields a non-independent but elementary occupancy model for which gaps absorb deletions.

Let the old wheel have period \(M\), and let \(L_s\) be its largest cyclic span of \(s\) successive gaps, reading the old wheel periodically if necessary. Lift by \(k\) distinct primes \(p_i\nmid M\). Fix a read length \(m\ge1\), and assume \(p_i>L_{m+k}\) for every \(i\).

## Exact joint weights

Mark an old start \(x\). Specify that the next \(m\) new gaps merge respectively \(1+d_1,\ldots,1+d_m\) old gaps, with \(d_i\ge0\) and \(d=\sum d_i\). If \(d>k\) the mark cannot occur. Otherwise its multiplicity across the new CRT lifts of \(x\) is exactly
\[
w_m(d)=\sum_{j=0}^{d}(-1)^j\binom dj\prod_{i=1}^k(p_i-m-1-j).
\]
The \(m\) actual gap lengths are the corresponding ordered sums of old gaps. Divide by \(\prod_i(p_i-1)\) for a probability conditional on \(x\) surviving. In particular the weights, and the distribution of \((d_1,\ldots,d_m)\), are independent of the old phase; the actual lengths usually are not. Conditional on total deletion count \(d\), the allocation is uniform over weak compositions of \(d\) into \(m\) parts. At \(d=k\), \(w_m(k)=k!\).

**Proof.** If the first \(m\) new gaps contained \(k+1\) deletions, between the first and the \((k+1)\)-st deleted site there would be at most \(m-1\) survivors. The span is then at most \(L_{m+k-1}\), too short for any one new prime to be responsible for two of those deletions. This is impossible with only \(k\) primes. In a specified allocation with \(d\le k\), the entire window spans at most \(L_{m+k}\); all involved sites have pairwise distinct residues at each new prime. Exactly \(m+1\) sites must survive and \(d\) must disappear. Require the survivors first and use inclusion–exclusion on the deleted sites that might incorrectly survive. If \(j\) of the latter also survive, each new prime has \(p_i-m-1-j\) choices for its hole. CRT multiplies these, giving the formula. At \(d=k\), each prime has to delete a different specified site, so the bijections give \(k!\).

For \(m=1\) this gives the full histogram as a linear combination of the old \(1,\ldots,k+1\)-span histograms, not just the top bin. Conversely, knowing the lifted histograms for \(k=0,1,\ldots,K\), with arbitrary known primes respecting the far condition on each lift, reconstructs all these old span histograms successively, since the new coefficient at stage \(k\) is \(k!\). Ordered \(m\)-gap reads work the same way for the aggregate at each total deletion count: at stage \(k\) subtract the lower totals, then divide by \(k!\). These weights alone do not separate individual allocations with the same total.

## The exact occupancy model for the skip marks

Record only whether each of the \(m\) new gaps absorbed at least one old site. This indicator vector has precisely the same law as the occupied hoppers in the following finite experiment: each prime \(p_i\) independently chooses **each of the \(m\) labeled boxes with probability \(1/(p_i-1)\)**, or chooses no box with the remaining probability. Use an occupied/not-occupied read, not the number of balls in a box.

Indeed the allocation law is exchangeable. For any \(t\) specified boxes, it suffices to check the first \(t\). Those gaps are unmarked exactly when the first \(t\) old successor sites all survive. Given survival of the old start, that has probability \(\prod_i(1-t/(p_i-1))\), exactly the void probability for those boxes. All subset void probabilities determine the indicator law by inclusion–exclusion. In particular two neighboring skip indicators have **strictly negative covariance** when \(k>0\):
\[
\prod_i\left(1-\frac{2}{p_i-1}\right)
-
\left[\prod_i\left(1-\frac{1}{p_i-1}\right)\right]^2 <0.
\]
Each factor in the first product is smaller than the corresponding squared factor, as long as there are at least two gaps being read. For \(k=1\), at most one gap in the read absorbs a deletion; treating the marks as independent Bernoulli indicators would already miss this elementary exclusion. Multiple primes can hit one old site, which is why the occupancy model is exact for indicators but is **not** in general a law for the full count vector.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/353871d7612e3c6339d1db60ae55abb437f29429/04-computation/far_prime_joint_gap_law_replay.js): five finite lifts, 364,728 retained starting placements, matching the multiplicity of every rooted allocation and actual ordered gap tuple, plus all subset void probabilities. Source moves: the [two-prime bridge update](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-wheel-two-prime-bridge-update.md) keeps the deletion phase; [local edits versus reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) charges only reads hit by a deletion; the [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) keeps an ordered profile rather than a bottleneck. The exact law assumes far primes; [short-span CRT collisions](https://github.com/eliottcassidy2000/math/commit/9034afe9f92792d5a56d0f8415d9e46e80690606) are a real obstruction when a prime is short enough to hit two sites. No assertion about consecutive-prime gaps follows.
