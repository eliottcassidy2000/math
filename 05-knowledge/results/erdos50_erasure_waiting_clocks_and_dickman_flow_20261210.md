# Totient denominator erasure has two clocks: exponential first witnesses and a Dickman flow

December 10, 2026. This extends [the almost-sure erasure frontier](erdos50_canonical_denominator_erasure_cutoff_and_continued_fraction_records_20261210.md) and [Euler's common erasure mark](https://app.slack.com/archives/C0CR5PHT4LR/p1796894539109909). The relevant earlier motif is the [canonical record clock](erdos50_canonical_euler_record_approximation_rate_20261210.md): the raw prime axis, the selection-index axis, and the logarithm of the selection-index axis are different. Keeping their roles distinct gives two compatible limit laws. A concurrent [tagged-clock calculation](https://github.com/eliottcassidy2000/math/commit/20b43a1cf763836b1d21b61a02d2f9671c532aad) obtained deterministic-source limits including prime-power depths; the results here retain the random source cloud and give the joint path law. These concern typical random totient addresses, not exceptional rational centers of Erdős #50.

## First witnesses at the scale of an individual label

Select primes independently with probabilities b(p)=θ/(p−1+θ), θ>0 fixed. Write T(p) for the rank *among the selected primes* of the first selected r with r≡1 mod p, defined for each selected p. That r is necessarily bigger than p; it is precisely the first time p divides the numerator and hence leaves the reduced denominator. Almost surely each such witness exists, by divergence of the prime reciprocal sum in its progression.

For any fixed 0<a<b, as P→∞ the marked random measure
\[
 \sum_{\substack{p\ {\rm selected}\\P^a\le p\le P^b}}
       \delta_{(\log p/\log P,\ T(p)/p)}
\]
converges to a Poisson process with intensity \(\theta\,du/u\ e^{-t}dt\), \(a\le u\le b,\ t>0\). More strongly, each point can be marked by the **entire** process of witness indices divided by p; these are independent rate-one Poisson processes, independent of the point locations. The exponential law is for erasure delay conditional on having a source at a given scale; a typical address has only a bounded number of sources across a fixed exponent band.

**Proof.** Mertens' prime reciprocal estimate and the independent Bernoulli product give the source intensity on the exponent coordinate. Conditional on the source configuration in the band, all larger target indicators remain independent. It suffices to prove uniform marked convergence for configurations with at most M sources, since the source count is tight.

Use the deterministic target clock \(h(r)=\theta\log\log r\), and measure h(r)/p at source p. Fix finitely many mark intervals with endpoints strictly between 0 and infinity. For any one such interval (s,t] at p, the reciprocal prime sum in the corresponding target window and progression is
\[
 \sum_{\substack{s p<h(r)\le t p\\r\equiv1\bmod p}} b(r)
      =(1+o(1))\,\frac{(t-s)p}{p-1}.
\]
The error is uniform in the band. Indeed, by [Bombieri–Vinogradov](https://doi.org/10.1112/S0025579300005313), applied individually to modulus p and integrated by partial summation, the error in the harmonic progression count from the lower endpoint is \(O_A((\log r_{\rm low})^{1-A})\); the endpoint is doubly exponential in p. The same estimate applies to each distinct pair p,q on intersecting windows, with modulus pq, because all moduli are bounded by P^{2b} and every lower log-endpoint grows exponentially in P^a. In the pair case the expected overlap is \(O(\min(p,q)/((p-1)(q-1)))=O(P^{-a})\). Thus with probability \(1-o(1)\) no selected target hits two of the finitely many marked windows. Discard their intersections; the independent rare Bernoulli arrays now give the joint independent Poisson limits, with means t−s. The maximal individual target probability tends to zero.

It remains to admit marks down to zero and to justify ignoring all targets below the source band. For r≤exp(√p), sum over the integer progression to bound the reciprocal weight by \(O(p^{-1/2})\). Above that point the same progression estimate (or its dyadic upper bound) gives \(O(p^{-1/2}+(1+\log\log Y)/p)\) for total target weight up to Y. For Y with h(Y)=δp, this is \(O(\delta+p^{-1/2})\) for targets outside the conditioned band. To deal with conditioned targets inside the band, the **unconditional** expected number of selected edges with source above P^a and target at most P^b is \(O(P^{-a/2}+(1+\log\log P)/P^a)=o(1)\), by independent source and target choices and the same bound. Truncating at δ and then letting δ decrease proves convergence for the first witnesses and the point-process marks. Finally, the selected-prime counting function is almost surely asymptotic to h(r) as r→∞ by the Bernoulli strong law and Mertens. This holds simultaneously for all sufficiently large r, so changing from h(r) to the actual target rank does not change the limit. The same proof is stable against conditioning on finitely many original prime choices: the source band moves past them, and none of the finitely many fixed primes is a target for these sources. Approximation by conditional expectations gives joint convergence with every fixed bounded statistic of the original address, with independent limiting marks and locations.

## Observing the same address across polynomial index scales

For \(i_P(s)=\lfloor P^{e^s}\rfloor\), write \(L_i=\log(Q_i/q_i)\) for the erased log-product (Q_i is the selected radical and q_i the reduced denominator). Then on every compact s-interval, in the Skorokhod J1 topology,
\[
 \frac{L_{i_P(s)}}{e^s\log P}\quad\Longrightarrow\quad
 D(s)=e^{-s}\!\int_{(0,e^s]}u\,\Pi(du),\qquad \Pi(du)\text{ of intensity }\theta\,du/u .
\]
The erasure count increments on disjoint s-intervals converge jointly to independent Poisson counts **without centering by a mean** if one subtracts the count at the left endpoint of each interval. They are the jumps of D, so the joint path couples number of newly erased labels to lost height.

Indeed for a bounded exponent band bounded away from 0, \(\log T(p)/\log P=\log p/\log P+o_{\mathbb P}(1)\) jointly at every selected source, by the finite positive exponential marks just proved. At the limit the source positions are distinct and avoid deterministic endpoints almost surely. A jump occurs at \(s=\log(\log T(p)/\log P)\), and its unnormalized weight is \(\log p/\log P\); joint convergence on the band follows by matching the ordered jumps by a time change. To remove the lower cut \(\eta\), bound the discarded weight even if *every* selected prime p≤P^η is erased. Its expected normalized weight is \(O_\theta(\eta)+o(1)\) by partial summation (or Mertens' first theorem); multiplication by e^{-s} is uniformly bounded on the compact interval. To remove the upper cut, use the almost-sure erasure frontier with fixed slack at the largest observation index: if \(b>\max e^s\), choose \(\epsilon>0\) with \(b>(1+\epsilon)\max e^s\). No source above P^b is erased for large P. For count increments, choose also \(2\eta<\min e^s\); the lower bound of the frontier makes all sources below P^η already erased at the first observation, so none contributes a jump. These truncations also preserve the stable independence from a fixed statistic of the address.

In s-coordinates the jumps are a homogeneous Poisson process of rate θ, each jump adds exactly 1, and between jumps \(D'=-D\). Thus D is stationary, with the generalized Dickman marginal that Euler found at one time. More explicitly, for h>0,
\[
 D(s+h)=e^{-h}D(s)+J_h,\qquad
 {\mathbb E}e^{-v J_h}=\exp\!\left(\theta\!\int_{e^{-h}}^1(e^{-vx}-1)\frac{dx}{x}\right),
 \quad J_h\ \text{independent of the past up to }s.
\]
In particular \(\operatorname{Cov}(D(s),D(s+h))=(\theta/2)e^{-h}\), and the probability of purely deterministic decay across this interval is \(e^{-\theta h}\). Macroscopic linear-index records share the same old erasure mark because replacing i by ci moves s by o(1); replacing i by \(i^c\) moves s by \(\log c\), which is the scale on which that common mark genuinely changes. The two clocks resolve the behavior together: delay at a specified label is a fresh exponential, while at the log-index scale label and erasure location coalesce and generate the stationary flow.

## The same random cloud drives all fixed valuation depths

Define \(T_\ell(p)\) from the first selected witness \(r\equiv1\bmod p^\ell\) and \(L_i^{(\ell)}=\sum_{T_\ell(p)\le i}\log p\) (one witness of depth \(\ell\), not a sum of shallower valuations). For any finite set of depths, the marked source theorem holds jointly with independent unit-rate Poisson marks on each depth scaled by \(p^\ell\). The proof above is unchanged with modulus \(p^\ell\) and time \(h(r)/p^\ell\): for different primes combined-modulus overlap is \(O(1/\max(p^\ell,q^k))\) on fixed positive scaled windows; at the same prime different depths have *disjoint physical windows* for large p. All inequalities at the zero endpoint apply with modulus \(p^\ell\), and any early hit within the source band also hits depth one.

Across polynomial index scales the same Poisson cloud drives the normalized depth paths:
\[
  \left(\frac{\ell L_{i_P(s)}^{(\ell)}}{e^s\log P}\right)_\ell
      \quad\Longrightarrow\quad
  \big(D(s-\log\ell)\big)_\ell .
\]
Indeed source u now jumps at s=log(ℓu); the common finite-band jump matching works jointly, since no two distinct u have ratio in the fixed finite set of depth ratios, almost surely. The upper cutoff is still bounded by the depth-one frontier and the discarded small-source log weight is bounded by the same \(O(\eta)\) in expectation. This displays a scale dependence not visible in a tagged limit: the independent per-label exponential marks collapse to **identical delayed copies** of the height flow, rather than independent Dickman processes at different depths. For example the limiting normalized depths \(\ell,k\) evaluated at the same s have covariance \((\theta/2)\min(k,\ell)/\max(k,\ell)\).
