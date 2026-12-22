# Erdős #25: charge only the surviving heavy core boundary

Let (n_i) be distinct increasing moduli and remove the class (a_i\bmod n_i) only at integers `m>=n_i`, as in [Chojecki’s truncated sieve](https://www.ulam.ai/research/erdos25.pdf). For each row choose **any** divisor (d_i\mid n_i) and set (q_i=n_i/d_i). On the full profinite residue space let (C_i) be the core cylinder (a_i\bmod d_i), and
```
F(z) = sum_i 1_(C_i)(z)/q_i,
K = intersection_(H>=1) closure{F>H},
S = intersection_i (complement of the undelayed full row i).
```
Write `delta=mu(S)` for the decreasing limit of finite-prefix densities. Then the actual truncated survivors A satisfy
```
0 <= delta - lower_d(A) <= mu(S intersect K),
upper_d(A) <= delta.
```
In particular a null **surviving** heavy boundary suffices for natural density, hence for the logarithmic density asked for in #25. No independence, core/private prime disjointness, or uniform hit variance is required for this criterion. The intersection with S matters; charging the whole heavy boundary can give a strictly worse result.

## Proof
Choose a clopen O containing K. Since the compact sets `closure{F>H}` decrease to K, some one of them lies in O. Hence F is bounded on its complement. Write that complement as a union of residue classes modulo one D. If a core meets it, the intersection contains a cylinder of Haar measure at least `1/lcm(d_i,D) >= 1/(D d_i)`. Integrating F over the complement yields
```
sum_(i: C_i meets O^c) 1/n_i <= D integral_(O^c) F dmu < infinity.
```
The delayed row count up to X is at most `X/n_i`, since with $0\le a_i<n_i$ every admitted point has form (a_i+k n_i) with $k\ge1$. The relevant tail outside O therefore has vanishing upper density. Inside O every eventual loss after a prefix belongs to that prefix’s survivor set intersected with O. The finite prefix is periodic apart from finitely many integers. Its intersected density tends down to `mu(S intersect O)`. Consequently the natural-density deficit is at most this quantity. Shrink O to K using clopen outer approximation and continuity of measure. The upper bound follows by comparing against every finite prefix.

## Strict comparison to the earlier criterion
The [variance-based heavy-boundary bound](https://github.com/eliottcassidy2000/math/blob/a124246cdc1a74585431d61116dc297ca8dc9430/research/heraclitus-erdos25-heavy-closure-boundary-beyond-wqo.md) can charge positive mass at finite-F points that are already removed by an earlier row.

For an explicit model put a positive-measure closed nowhere-dense set L inside the odd 2-adic chart. It can be built by listing a countable clopen basis of that chart and removing a tiny subcylinder from each basis element not already meeting the removed open set, with total removed mass less than a quarter. Use modulus 2 to delete the whole odd chart. In its open subset `odds \ L`, write the maximal disjoint cylinders as `J_j`; assign to each `J_j` enough fresh odd primes (q) for their reciprocal sum to exceed (2^j) and the core modulus of (J_j). Each `J_j` receives only finitely many rows, each with modulus `d*q` and any private residue. Every neighborhood of a point of L meets infinitely many `J_j`: otherwise remove the finitely many clopen cylinders from the neighborhood to contradict nowhere denseness. Thus the heavy boundary is exactly the lift of L, although F is finite everywhere and the reciprocal-modulus sum diverges. The heavy boundary has positive mass but is disjoint from S. Global private-hit variance even holds here (distinct odd primes and a deterministic initial row), so the old boundary criterion fails specifically because it charges already-dead points. This example is deliberately transparent; it does not imply the condition for arbitrary #25 inputs.

The next useful test is to find core factorizations whose unbounded local mass on the survivor support is forced by an explicit first-kill obstruction, rather than by the undelayed ambient tail.
