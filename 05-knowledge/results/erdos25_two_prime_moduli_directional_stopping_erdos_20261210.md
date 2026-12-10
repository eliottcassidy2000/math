# Erdős #25: natural density for linear prime supports by rainbow stopping

**Proved.** Let the distinct prime supports of the moduli have size at most \(r\), and let any two distinct supports intersect in at most one prime. The activated union has natural density equal to its full Haar union under either of the following uniform assumptions:

1. Each modulus carries at most \(B\) distinct residues (exponents arbitrary).
2. For each distinct support, its moduli split into at most \(B\) divisibility chains. A modulus may carry **arbitrarily many residues**, and the exponents need not be bounded. In particular, one modulus per exact support suffices with no residue multiplicity limit.

Different supports may reuse a prime arbitrarily often, and there need be no fixed hub set. This is a sufficient case of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not the unrestricted conjecture. In the singleton case, the existing [squarefull-kernel theorem](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation) already handles arbitrary bounded rank without the linearity hypothesis. The advance here is a different method and the arbitrary-multiplicity version with unbounded exponents; bounded total prime rank with multiple residues was already covered by [the finite rank bound](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank). The two-prime special case also connects to [Ramanujan's marked-edge packing](erdos25_all_two_prime_moduli_fractional_cover_20261210.md).

## 1. First give the primes a finite rainbow coloring

Assume first that every support is rainbow under one coloring of the primes by \(K\) colors. A prime \(p\) is a coordinate with law uniform on \(\mathbb Z_p\); the coordinates are independent. For each support \(S\) of size at least two, let \(A_S\) be the Haar event of hitting some rule at that support. For \(p\in S\), write \(\alpha_{S,p}(x_p)=\Pr(A_S\mid x_p)\). Its depth-\(d\) version counts only rules whose \(p\)-exponent is at most \(d\), and is constant on cylinders modulo \(p^d\). The depth-\(d\) load at \(p\) is the sum of these versions over \(S\ni p\). It increases pointwise to the full load, by monotone convergence.

Fix \(T>0\). At \(p\), stop at the first matching prefix whose load exceeds \(T\). These stopping prefixes are pairwise disjoint at that prime. Add each as a new activated rule at its own prime-power modulus. Delete any old rule whose tag at any of its primes lies inside one of these prefixes, since the corresponding gate covers every one of its old activated hits and activates no later. Rules on a single prime are allowed independently and need not be included in the loads.

The Haar overcover is at most \(K e^{-T}\). Indeed, condition on **all coordinates of one color**. If there is a stopped prime of that color, choose the least such prime \(p\), a choice measurable in those coordinates. Every other prime in its incident supports has a different color. By linearity the sets \(S\setminus\{p\}\) for distinct \(S\ni p\) are disjoint. Hence the events \(A_S\) are independent conditional on the color coordinates, and the probability that none hits is at most
\[
 \exp\left(-\sum_{S\ni p}\alpha_{S,p}(x_p)\right)\le e^{-T}.
\]
This estimate controls false coverage by every gate of the selected color at once; it does not sum errors over primes or need any bound on their degrees. Union-bound over the \(K\) colors. This combines the type of one-coordinate stopping used in [the hub filtration](erdos25_local_hub_filtration_activated_stopping_20261210.md) with linear supports, but requires no localization window for integer counting.

## 2. The unpromoted events have a uniform second-moment estimate

Use \(A'_S,\alpha'_{S,p}\) for the remaining rules. For every \(p\) and every \(x_p\), \(\sum_{S\ni p}\alpha'_{S,p}(x_p)\le T\): if there was a stop, every retained matched tag is strictly shallower than it, and if there was no stop the original load is at most \(T\).

For a finite set of remaining supports, put \(W=\sum_S\mu(A'_S)\). Disjoint supports are independent. Supports meeting exactly in \(p\) are independent conditional on \(x_p\), so summing their ordered positive covariance contributions is bounded by
\[
 \sum_p\int\left(\sum_{S\ni p}\alpha'_{S,p}\right)^2
 \le T\sum_p\sum_{S\ni p}\mu(A'_S)
 \le rTW.
\]
The variance of the number of hits is at most \((1+rT)W\). If \(W\) is unbounded, finite old subfamilies have Haar union approaching one (approximate each \(A'_S\) by finite unions), and finite activated approximations already give density one.

Otherwise the sum of the remaining support masses is finite. Under assumption 1, the reciprocal sum at each support is at most a fixed multiple of its Haar union mass, as follows. For moduli \(m\le n\) on the same support with exponent vectors \(e,f\), the total log-prime weight of positive differences dominates that of negative differences. Thus
\[
 \frac{\gcd(m,n)}{n}\le 2^{-\|e-f\|_1/2}.
\]
The intersection of one residue at \(m\) with one at \(n\) has measure at most \(m^{-1}2^{-\|e-f\|_1/2}\). The kernel sum over \(f\) is bounded in rank at most \(r\); the at most \(B\) labels per modulus multiply that bound by \(B\). The second moment of the number of hits in a finite same-support group is therefore at most a constant times its first moment, and Cauchy–Schwarz gives the claimed comparison. This is the same-support kernel from the earlier sparse-support method, with a different global argument.

Under assumption 2, within each divisibility chain retain only inclusion-maximal cylinders. Every original cylinder has such a containing ancestor, since its modulus has only finitely many divisors; any ancestor activates no later. The retained cylinders are disjoint in that chain. Thus the reciprocal sum after pruning all chains is at most \(B\) times the Haar support mass. Again the whole residual reciprocal sum is finite after allowed pruning. Each original activated residue rule hits at most \(X/q\) integers up to \(X\), so this summability gives natural finite-prefix approximation.

The union of prime-power gates (and any pure prime-power rules) also has natural finite-prefix approximation. Prune its cylinders separately at each prime to disjoint maximal prefixes. If the remaining reciprocal sum is finite, use the activated sum bound. Otherwise the disjoint-prime product for the unions of the prefixes has full Haar coverage, so finite sets of gates suffice in the limit. This argument allows arbitrary multiplicities at a prime power. We have proved natural density for the stopped overcover. Its Haar mass is at most \(\mu(U)+K e^{-T}\), where \(U\) is the original full union. Let \(T\to\infty\) and use finite prefixes of the original family for the lower bound.

## 3. Remove the coloring by averaging, not by finding a global coloring

Give every prime an independent uniform color from \(K\) colors and retain just the rainbow supports. For each realization, the retained system satisfies the preceding theorem. At any integer \(n\) hit by the original activated family, pick one deterministic witnessing rule. Its support is rainbow with probability at least \(1-\binom r2/K\). Thus the expected retained counting proportion at each \(X\) is at least \(1-\binom r2/K\) times the original proportion. Bounded convergence and the proved natural density for every rainbow subfamily bound the limit of the expected proportion by \(\mu(U)\). Letting \(K\to\infty\) gives the required upper bound, and finite original prefixes give the lower bound. No finite coloring of the original prime conflict graph is asserted or needed.

**Stress case.** In disjoint finite prime pools with reciprocal mass about one each, allow all pairs \(p,q\) in a pool. In pool \(j\) take the full modulus \((pq)^{j+1}\) and all residue lifts of \(0\bmod pq\). There is exactly one full modulus per support but unbounded exponent, residue multiplicity, and prime reuse. The Haar mass summed over the pair groups diverges. The prime conflict graph has cliques of unbounded order, so the rainbow averaging step is not equivalent to a finite coloring of it. The argument does not cover arbitrary distinct supports sharing two or more primes: after conditioning on one prime, the remaining support groups need not become independent.

## 4. Chain blocks allow unbounded actual prime rank

There is a useful genuinely higher-rank version. Partition the primes into disjoint coordinate blocks \(P_b\), each finite or infinite. In each block choose **one increasing divisibility chain** \((h_{b,j})\) of block moduli, including \(h_{b,0}=1\), and allow each modulus to pick one element of that chain. Its support is now the set of blocks with a nonunit chosen factor. Require at most \(r\) blocks per support and at most one shared block between distinct supports. Keep either of the multiplicity/chain hypotheses at the start of the note, with support read as block support. Then the same conclusion holds, with no bound on the actual number of primes in a single rule, or the number of shared primes in that one common block.

To verify this, a prefix is now a residue modulo \(h_{b,j}\) in the product \(\prod_{p\in P_b}\mathbb Z_p\). The prefixes are still nested or disjoint, and stopping at such a prefix uses a divisor of the old modulus. Condition on all blocks of one color, rather than on individual primes. Distinct incident supports still have disjoint residual coordinates after their shared block is fixed, and covariance in the unpromoted system is the same conditional calculation. The family of gates has natural finite-prefix approximation just as before: within a block use disjoint maximal prefixes, and between blocks use independence if the sum of their probabilities diverges. Under assumption 1, the same-support second moment uses the vector of chain indices. Each step in a chain increases the factor by a ratio at least 2, and the block factors are pairwise coprime. Ordering the full moduli as \(m\le n\) therefore gives \(\gcd(m,n)/n\le2^{-\|j(n)-j(m)\|_1/2}\), by the same positive-versus-negative log-ratio comparison. Assumption 2 uses whole-modulus divisibility chains exactly as before. Finally color the blocks independently and average.

For example, replace each prime in the previous stress case by a disjoint block containing that prime and an increasing number of other primes, and fix one nonunit chain factor per block equal to their product. For a pair of blocks use the product of their two factors and all lifts of zero modulo the product of the two distinguished primes. The pair-group masses are unchanged, hence still nonsummable; each modulus has unbounded actual rank and can have arbitrarily many exponent-one primes. The underlying prime supports of distinct rules meeting at one large block can share arbitrarily many primes, even though the block supports are linear. There is no fixed finite set of exceptional primes, and every step still has only two block coordinates.
