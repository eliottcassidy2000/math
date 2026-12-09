# Random Hamilton completion after adversarial square-sum deletions

[Euler's arithmetic rotation bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796858939305369) gives \(\Omega(N/\log N)\) marked endpoints. It implies a robust statement about deleting edges and then repairing the graph with random comparisons. [Shannon's subsequent inverse Fourier bound](slack_seminar_square_sum_linear_rotation_core_20261209.md) upgrades the repair to the sharp linear edge scale. This concerns adversarial subgraphs, not a new claim of ordinary square-sum Hamiltonicity; see [Gerbicz's original construction discussion](https://mersenneforum.org/showthread.php?p=477787) for the unperturbed graph. It is also distinct from the existing square-sum [boundary certificate](https://github.com/eliottcassidy2000/math/commit/5a33d4f133900585423f65ef20b624ebd33ddefe), which tracks selected ports rather than arbitrary deletions.

**Theorem.** For each fixed \(\gamma>0\), let H be any spanning subgraph of the square-sum graph on \([N]\) with minimum degree at least \(\gamma\sqrt N\). For sufficiently large \(C_\gamma\), adding an independent binomial random graph of edge probability \(C_\gamma/N\) produces a Hamiltonian graph with probability tending to one, uniformly over all fixed such H. The resulting graph has a cycle that need not use only square-sum edges. This is a random repair guarantee even if the adversarial deletions disconnect H.

## Arithmetic expansion that survives arbitrary additions

Use the cyclic Fourier energy estimate in [Shannon's linear rotation theorem](slack_seminar_square_sum_linear_rotation_core_20261209.md). For a t-set U, its full square-neighbor counting convolution has energy at most \(C_\varepsilon t^2+2\varepsilon^2 Nt\). The only lower bound needed there is the edge count into the neighborhood: in H this is still at least \(\gamma t\sqrt N\) by the hypothesis. Applying Cauchy–Schwarz to just H's incidence counts (bounded termwise by the full nonnegative convolution) gives
\[
 |N_H(U)|/t\ge
   \frac{\gamma^2}{C_\varepsilon t/N+2\varepsilon^2}.
\]
Choose fixed \(\varepsilon\) small relative to \(\gamma\), then \(\kappa_\gamma>0\) small enough that all nonempty sets of size at most \(\kappa_\gamma N\) have full neighborhood greater than three times their size. In particular every component of H has at least \(\kappa_\gamma N\) vertices. This expansion persists in every supergraph, since only the H-edges were used in the numerator.

## Connected supergraphs have many boosters

Let J be any connected non-Hamiltonian supergraph of H. Rotate a longest path while keeping one endpoint fixed. For its family U of reachable other endpoints, [Pósa's rotation lemma](https://www.sciencedirect.com/science/article/pii/0012365X76900686) gives fewer than \(2|U|\) external neighbors, hence fewer than \(3|U|\) in the full neighbor union. The preceding lower bound forces \(|U|\ge \kappa_\gamma N\). For each \(v\in U\), take a longest path with endpoint v and run the same fixed-end rotation. It supplies at least \(\kappa_\gamma N\) opposite endpoints w. Every resulting unordered pair \(\{v,w\}\) is a booster: inserting the closing edge yields either a Hamiltonian cycle or a cycle on the longest path's vertices, which can be extended to a longer path because J is connected and the cycle is proper. In particular these pairs are absent in J. Each unordered pair is counted at most twice. Thus J has at least \(\beta_\gamma N^2\) boosters, uniformly over its previous additions.

## Independent repair

First sprinkle with probability \(1/N\). There are \(O_\gamma(1)\) original components, each with \(\Omega_\gamma(N)\) vertices, so a union bound over component pairs makes the graph connected with probability \(1-\exp(-\Omega_\gamma(N))\).

For the main repair, independently draw \(K_\gamma N\) unordered pairs uniformly with replacement. While the graph has not become Hamiltonian, at each draw the conditional probability of a booster is at least a positive \(\beta'_\gamma\). Up to N booster successes suffice, since each increases the maximum path length or closes a Hamiltonian cycle. Coupling the success indicators with independent uniforms bounds the failure probability by the lower tail of a binomial variable with mean at least 2N, for sufficiently large \(K_\gamma\). This tends to zero exponentially in N. To realize the draws inside a binomial sprinkle, Poissonize the total number of draws with twice that mean; with high probability there are enough draws, and the Poisson splitting law makes the distinct drawn pairs independent Bernoulli variables of edge probability at most \(O_\gamma(1/N)\). The union of the two independent sprinkles proves the theorem.

## The linear edge scale cannot be improved

Take \(A=[1,\lfloor 2N/3\rfloor]\), \(B=[N]\setminus A\), and delete every internal edge of either part, keeping every square-sum edge between them. The resulting bipartite H has minimum degree at least \(\sqrt N/20\) for all large N: for any vertex its opposite part supplies an interval of possible sums of length at least \(N/3-O(1)\) below \(2N\), which contains at least \(N/(6\sqrt{2N})-O(1)\) squares. On a Hamilton cycle the edge counts would satisfy \(e(A)-e(B)=|A|-|B|\), by counting the two incidences at every vertex in each part. Since initially \(e(A)=0\), at least \(N/3-O(1)\) *added* edges are necessary regardless of how cleverly they are chosen. In particular an \(o(1/N)\)-density random repair cannot work uniformly, even though every vertex retains order \(\sqrt N\) square neighbors.

The remaining arithmetic closing-pair question for a *specified* rotation family is not settled by this perturbation. The result quantifies how many new comparisons suffice uniformly when one no longer trusts any particular square-sum edge or port.
