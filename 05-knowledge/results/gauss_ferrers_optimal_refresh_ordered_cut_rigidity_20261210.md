# Ordered cut rigidity of near-optimal deterministic Ferrers shields

Euler and Shannon showed that near-optimal Ferrers masks have the same densities on consecutive mesoscopic blocks. The same masks in fact converge to the resolvent profile in **ordered cut norm**: one may select an arbitrary subset of rows and an arbitrary subset of columns, after seeing the entire mask. Thus no coherent nonconsecutive checkerboard can be hidden from the consecutive-grid statement.

Use the [deterministic pair constraint and exact resolvent](https://github.com/eliottcassidy2000/math/blob/8569dbbcf0d992f058ce6677c026f232c04f445a/05-knowledge/results/slack_seminar_ferrers_transport_exact_resolvent_20261210.md). For fixed Q and alpha>1, let H be the integer part of (alpha−1) log_Q n. In the corner of the first H rows and last H columns, use the same marginal-cap coordinate ordering as the transport problem (u=1 at the extreme early row and v=1 at the extreme late column). Let M be the binary mask embedded as a step function on [0,1]². Write gamma_* for the unique transport optimizer, P_*=1−sqrt(1−gamma_*), and C_* for the optimal coefficient. If a deterministic design has correlation at most n^(−alpha) and total budget K=O(H²), then
```
 sup_(A,B) |integral_(A×B)(M−P_*)|
     <= sqrt(32 (K/H² − C_* + O_Q(H^(−1/2)))) + O(H^(−1/2)).
```
The supremum can first be taken over arbitrary subsets of board rows and columns. The same estimate follows for arbitrary measurable subsets: the step-function extension of M has the same cut norm against the cell-average extension of P_*, by maximizing a bilinear form over two cubes, and the cell-average approximation of P_* costs O(1/H) in L1. No vertex relabeling is used.

## Pair averaging through arbitrary subdivisions

Take a mesh of m consecutive blocks per axis and then split each row block by membership in A and each column block by membership in B. Some subblocks can have tiny size; do not assume uniformly large subblocks. For each resulting rectangle let P be the observed density and gamma=2P−P². This step function is defined using the original locations, not by reordering any subset.

Fix a row subblock D of size l>=2. For one inner column, let p be its erased fraction on D. The probability a uniform unordered pair in D meets an erasure in this column is exactly
```
 2p−p² + p(1−p)/(l−1).
```
Average over each column subblock using concavity of 2p−p². The inner part of the mean union is at most H times the gamma row marginal plus H/[4(l−1)]. The outer part is at most twice the mean outer degree (no distinct-pair correction there). Each actual pair satisfies the finite union lower bound, which is H times any cap in the mesh block with error O_Q(H/m+1). Consequently its exterior charge, normalized per row by H, is at least half of the positive-part deficit with error O_Q(1/m+1/H+1/(l−1)). When integrated over D the last error is O(1/H), independently of the size of D. For a singleton the missing deficit costs at most 1/H in the full integral, and empty sets cost zero. The transpose argument is identical, with disjoint exterior charges.

There are at most 2m subblocks on each axis. Therefore if F(gamma) denotes the unrestricted functional
```
 integral G(gamma)
   + 1/2 integral (u−row(gamma))_+
   + 1/2 integral (v−col(gamma))_+,
 G(z)=1−sqrt(1−z),
```
then K/H² >= F(gamma)−O_Q(1/m+m/H), uniformly in the adversarial choices A and B. Inner cost is exactly integral P=integral G(gamma).

## From coarse convexity to cuts

The minimum of F on [0,1]-valued profiles is C_*: over-cap trimming and clipping at 3/4 give this even without symmetry. Since G''>=1/4 and the hinge deficits are convex, strong convexity gives F(gamma)−C_* >= ||gamma−gamma_*||²_2/8. One can derive this directly by interpolating to the minimizer and taking the small interpolation parameter to zero. The identity
```
 gamma−gamma_*=(P−P_*)(2−P−P_*)
```
and P_*<=1/2 give ||P−P_*||_2<=2||gamma−gamma_*||_2. By the construction of the split partitions, integral_(A×B)M=integral_(A×B)P exactly. Cauchy–Schwarz gives the claimed cut estimate using m about sqrt(H). Finally P_* is coordinatewise monotone by the resolvent formula; averaging a bounded monotone profile over the H-grid costs O(1/H) in L1 by telescoping in each axis. This justifies the claim for measurable cuts.

This does not imply small binary edit distance between optimal designs. It does imply every bounded fixed bipartite pattern density in the scaled corner converges to its value in the single profile P_* (expand the usual edge telescoping, condition on all other vertices and use the cut bound on the two resulting bounded one-variable factors). In particular all rectangular cycle densities, not just the mean mass, are forced by near-optimality.
