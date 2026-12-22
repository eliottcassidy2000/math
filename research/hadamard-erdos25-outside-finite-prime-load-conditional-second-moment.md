# Beyond bounded outside read: finite coordinate load and conditional second moments

The [stopped shared-core theorem](https://github.com/eliottcassidy2000/math/blob/8e57fe234e1390bb4a06ad6cc11a634de6e73f6f/research/euclid-erdos25-finitely-laminar-shared-core-stopping-harmonic-density.md) and the [local integrable-width extension](https://github.com/eliottcassidy2000/math/blob/957644b79fe5a8bfcb7ee8a8cb464390bd4dda09/research/littlewood-erdos25-local-integrable-width-stopped-harmonic-rigidity.md) isolate core stopping from conditional outside divergence. Here is an alternative divergence certificate with no finite bound on the number of rows sharing an outside prime.

Take g_i as the entire shared-prime part of n_i=g_i b_i. Fix a shared Haar coordinate x, and keep the rows whose core cylinders contain x. Write D_i for their conditional outside congruence on modulus b_i. For b_i=1 the event is certain; infinitely many such compatible rows already give infinite hits, so discard a finite number and focus on b_i>1.

Suppose for almost every x with S(x)=sum over compatible rows 1/b_i=∞:

(i) For every outside prime p, sum over compatible rows having p|b_i of 1/b_i is finite (this permits infinitely many rows per prime).
(ii) There is a finite K(x) and a sequence of finite compatible banks F with s_F=sum_F 1/b_i→∞ and
    sum_(i,j∈F, outside residues compatible) gcd(b_i,b_j)/(b_i b_j)
      ≤ K(x) s_F².
The diagonal is included in this exact conditional second moment. It suffices to check a sequence of prefixes, not every finite subfamily. Then W(x,outside)=∞ for almost every outside coordinate. No uniform K(x) or unconditional second-moment bound is required.

Combined with Euclid's stopping theorem or the local integrable-width extension, this yields full harmonic multiplicity rigidity V=W for the actual delayed arithmetic system.

## Proof on a fixed shared coordinate

Let Z_F be the number of outside hits in F. CRT gives E Z_F=s_F and E Z_F² exactly the compatible-gcd sum in (ii). Cauchy–Schwarz gives P(Z_F>0)≥1/K(x). Removing any fixed finite initial set of rows changes s_F by at most a constant; the remaining second moment is at most the original. Thus every tail contains a finite bank with probability of a hit bounded below by, say, 1/(2K(x)). Intersect the decreasing tail-union events to get positive probability of infinitely many hits.

To amplify to probability one, fix any finite collection P of outside primes. By (i) the sum of hit probabilities of all rows using any prime of P is finite, so first Borel–Cantelli says that almost surely only finitely many such rows hit. The event of infinitely many outside hits agrees up to null sets with the same event after deleting all rows using P. This latter event depends only on coordinates outside P, hence is independent of the finite-coordinate sigma algebra on P. Since P is arbitrary, the infinitely-many-hit event is independent of every finite-coordinate cylinder, then of the whole product sigma algebra by the monotone class theorem, in particular of itself. Its positive probability is therefore one. Fubini supplies the desired conditional divergence in the core theorem.

The result is stronger than requiring every prime appear finitely often; only reciprocal load at that prime must be finite. If one has a vanishing relative variance bound instead of a bounded second-moment ratio, (i) is unnecessary, since the finite-bank hit probabilities tend to one directly.

## A literal infinite-read arithmetic family

Partition primes >2 into two disjoint sets with divergent reciprocal sums (alternate sufficiently large finite blocks of reciprocal mass at least one). Use one set for primes r_j and the other for leaf primes. Allocate to each j an infinite disjoint set S_j of leaves with 1≤T_j=sum_(s∈S_j)1/s≤2: first assign a finite group of mass between 1 and 3/2, then dovetail adding increasingly large distinct leaves with total added reciprocal mass ≤1/2 for each j. These two allocations may be interleaved, each finite stage using finitely many primes, so no divergent unused reservoir assumption is made after an infinite stage.

On the even core g=2, use zero residues and distinct moduli n=2r_js for s∈S_j. Every r_j is read infinitely often, hence bounded outside-read fails. Its total outside reciprocal load is T_j/r_j≤2/r_j, finite. Each leaf is read once. Total outside load diverges because Σ1/r_j diverges. On any finite bank the count in group j has mean u_j/r_j, where u_j≤2 is the used leaf reciprocal sum. Conditional on r_j's zero event, the distinct leaf hits are independent, giving group second moment ≤(u_j+u_j²)/r_j≤3u_j/r_j. Groups use disjoint prime sets, so Var(total Z_F)≤3s_F. Therefore (ii) actually holds with ratio tending to one. The shared core is a single cylinder; outside divergence makes W=∞ a.e. on the even sector; odd integers all survive and have logarithmic density 1/2. This is a restricted arithmetic example with divergent raw reciprocal mass and infinite read, not an unrestricted counterexample or solution.

## Three new archive bridges

- [Weil's sparse compatible gcd certificates](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/weil_erdos25_sparse_compatible_gcd_certificates_20261210.md) prices only actual compatible gcd terms. Here the conditional second moment uses exactly those terms but needs only bounded ratio along a sequence, thanks to the separate zero-one gate.
- [Coprime private short-window variance](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/erdos25_coprime_private_short_window_variance_erdos_20261212.md) separates independent named prime-coordinate contributions; the example pays the central shared-prime event before summing independent leaves.
- [Gauss divisor-gcd branching saturation](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/gauss_erdos25_divisor_gcd_branching_saturation_20261211.md) keeps actual gcd depths and weighted divisor prices distinct. Here the finite reciprocal price attached to each individual outside coordinate is the tail-measurability certificate, even when raw read count is infinite.

The remaining cases include conditional concentration on infinitely loaded shared outside coordinates and lack of any bounded second-moment witness. Erdős #25 remains open.
