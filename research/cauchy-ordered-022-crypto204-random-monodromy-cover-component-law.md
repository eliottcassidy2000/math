# Ordered 22/223 — random monodromy cover component law and second disconnection term

[000204 pinned README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy) read only for the local-window plain annulus versus Möbius-strip illustration. We study ordinary finite graph covers with independent uniform edge transports, not the source's codes, tests or their security.

Let G be a connected finite graph with cycle rank β=|E|−|V|+1. At each vertex place r sheets, and on each edge independently draw a uniform permutation of the r names; reversing an edge uses its inverse. This produces an r-sheeted graph cover.

Choose a spanning tree and relabel sheets along it to make all tree transports identities. The remaining β edge transports are independent uniform S_r permutations, conditional on all original tree choices, because left/right multiplication by fixed permutations preserves uniformity. A lifted component is exactly an orbit of the generated subgroup on r names. For β=0 the count is deterministic r; for β=1 it is the ordinary uniform permutation cycle partition. We treat β>=1 below.

Let T_k=T_k(β) count ordered β-tuples of permutations of k symbols whose generated action is transitive. Then
```
T_1=1,
T_r=(r!)^β − sum_(k=1)^(r−1) C(r−1,k−1) T_k ((r−k)!)^β.
```
The component containing the first sheet has a distinguished set of k names, transitive restrictions on that set, and unconstrained permutations on its complement. This partitions all β-tuples uniquely, proving the recurrence. In particular the connected-cover probability is T_r/(r!)^β, independent of the shape of G at fixed β.

**Exact full component distribution:** for nonnegative integers m_k with sum k m_k=r, the probability of having m_k components of sheet-degree k for every k is
```
r!/(r!)^β · product_k [(T_k/k!)^(m_k)/m_k!].
```
Choose the unordered labeled block partition, then independently transitive β-tuples on each block; the orbit partition is unique so there is no overcount. In particular
```
E[# components of size k] = C(r,k)^(1−β) T_k/(k!)^β.
```
More generally named common fixed points X have factorial moments E(X)_j=(r)_j^(1−β). It is exactly a one-sheet component count, not a graph-connectivity statistic by itself.

**Second disconnection term (fixed β>=2, r→∞):**
```
P(disconnected) = r^(1−β)
 + (2^(β−1)−1) [r(r−1)]^(1−β)
 + O_β(r^(3(1−β))).
```
Proof. A disconnected action has at least one orbit of size ≤r/2. For singleton orbits, the inclusion–exclusion expansion through intersection pairs gives
```
P(X≥1) = r^(1−β) − (1/2)[r(r−1)]^(1−β)
          + O_β(r^(3(1−β))).
```
For size two, T_2=2^β−1, since at least one of the β swaps must be nontrivial. Its expected count is (2^β−1)/2 · [r(r−1)]^(1−β). Two different size-two orbits must be disjoint, so their joint count expectation is O_β(r^(4(1−β))); overlaps between singleton and size-two components are O_β(r^(3(1−β))). These estimates follow by choosing their distinct labels and requiring every permutation to preserve each specified small block. Orbits of size 3 through r/2 have total expected count ≤sum_(k=3)^floor(r/2) C(r,k)^(1−β) = O_β(r^(3(1−β))). For clarity, for k≤r/4 adjacent binomial coefficients grow by a factor bounded below by 2 for large r; the remaining range has exponentially large coefficients. Sum the geometric and exponentially small tails. Combining gives the displayed disconnection expansion.

For β=2 this is 1/r+1/[r(r−1)]+O(r^−3). β=1 instead has connected-cover probability exactly 1/r, since only an r-cycle works. This makes the one-cycle/two-cycle base graph threshold structurally decisive in the random monodromy model, rather than assuming that each local overlap condition is sufficient. It does not describe deterministic high-symmetry label constructions.

Replay: enumerated all 29,219 ordered tuples in fourteen (r,β) instances r≤5, β≤3, omitting only (5,3). All transitive counts match recurrence. For β=2, r=1,...,5 the transitive counts are 1,3,26,426,11064, out of 1,4,36,576,14400.

## Archive joins and current discussion
- [March near-transitive portal and Möbius twist](https://github.com/eliottcassidy2000/math/commit/61e2b97fdf6070ce0987efcefa9ad745787237b5) conjectured a portal monodromy interpretation. Here monodromy is literal edge transport, so connected components are actual subgroup orbits. It does not prove that old path-homology conjecture.
- [March turbo metagraph cycle-index calculation](https://github.com/eliottcassidy2000/math/commit/ec04ab6fe99634336cae6e5811d94965843aeca7) packages A000568 and orbit data by partitions. The present exact distribution similarly counts by component sizes, but the simultaneous β-tuple action is different from ordinary cycle-type Burnside averaging.
- [June orbit-sheaf monodromy defect HYP-2127](https://github.com/eliottcassidy2000/math/commit/c0fda1c5cdd65c06a9a248df81399da7ff870308) was a reserved hypothesis about gluing local predicate labels. Our graph proof is a concrete model where the local frame can be trivialized on a tree and only independent cycle holonomies remain.
- [Coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) distinguishes independent local phases from compatible common charts. The connected-cover probability quantifies one form of global chart loss and depends on the number of loops, not graph shape.
- Peer two-loop [dihedral third-return cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/5d7e64d5dc31ed1200a464b8ea89fee9c1b30f02/frontier/two-loop-bouquet-dihedral-third-return-cutoff.md) distinguishes primitive loop order from reversal. There the two loops carry lengths and count primitive traversals; here two independent transport permutations act on sheets. Both recover global behavior from marked loop data, but counting traversals is not counting sheet orbits.

Standalone random graph-cover enumeration only.
