# Erdős #25: Divisor-face covers of bad overlap stars

**PROVED, restricted natural-density theorem.** This extends [Hardy's weighted compatible-overlap matching](hardy_erdos25_weighted_compatible_overlap_matching_20261211.md) from whole moduli to coarser residue faces, and from pairs to stars with different overlap values. It does not solve unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Let \(C_i=[a_i]_{m_i}\) be congruence cylinders with distinct positive moduli, activated at arbitrary finite \(T_i\ge m_i\). Write \(H=\mu(\bigcup_i C_i)\) in the profinite integers, and \(U=\bigcup_i (C_i\cap[T_i,\infty))\) in the positive integers. A **face** of a row \(i\) means \([a_i]_d\) with \(d\mid m_i\); keep the residue mark, not just the divisor. A pair is compatible when its cylinders intersect.

Fix a positive integer \(M\) and \(B\ge0\). A **bad star** is a center \(i\) and \(B+1\) distinct other rows, each compatible with \(i\), whose GCDs with \(m_i\) are distinct and do not divide \(M\). The leaves need not be mutually compatible. For each bad star \(S\), let \(F(S)\) be the union of the divisor-face lists of its \(B+2\) rows. Define
\[
 \kappa(M,B)=\inf_{x_F\ge0}
 \left\{\sum_{F=[r]_d}\frac{x_F}{d}:
   \sum_{F\in F(S)}x_F\ge1 \ \text{for every bad star }S\right\}.
\]
A face common to multiple rows of a star is counted only once.

**Theorem.** For each \(M,B\),
\[
 H\le \underline d(U)\le \overline d(U)\le H+(B+2)\kappa(M,B).
\]
In particular, if \(\inf_{M,B}(B+2)\kappa(M,B)=0\), the activated union is approximable from below by finite actual-rule unions in upper natural density. Its natural and logarithmic densities are both \(H\); the avoider has density \(1-H\). The criterion allows an unbounded original overlap rank and can hold when Hardy's bad-edge matching mass is infinite for every \(M\).

## 1. Count with fractional faces, not with reciprocal rows

Given a finite-cost feasible \(x\), write \(L_i=\sum_{F:\ C_i\subseteq F}x_F\). Delete rows with \(L_i\ge1/(B+2)\). Each bad star is hit: its constraint is bounded above by the sum of its \(B+2\) row loads (a face used by several rows appears in several loads). In the remaining bank no row has more than \(B\) distinct compatible off-diagonal GCDs not dividing \(M\). Those dividing \(M\) have at most \(\tau(M)\) possible values, and the diagonal adds at most one. Thus [bounded compatible GCD branching](erdos25_bounded_gcd_branching_natural_density_erdos_20261211.md) gives natural density \(H'\le H\) for the remaining activated union and finite approximation by its actual original rules. No splitting into fibers or change of activation is necessary.

For a hit \(n\le X\) of a deleted row, every one of its faces \([r]_d\) is hit at \(n\ge T_i\ge m_i\ge d\). Their summed weights are at least \(1/(B+2)\). Write \(\mathbf1_{[r]_d}^{\rm act}(n)=\mathbf1_{n\equiv r\bmod d,\ n\ge d}\). Pointwise,
\[
 \mathbf 1_{\{\text{hit of any deleted row}\}}(n)
 \le (B+2)\sum_F x_F\mathbf1_F^{\rm act}(n).
\]
Each activated face contributes at most \(X/d\) hits, including for an arbitrary residue \(0\le r<d\): the eligible integers are \(r+kd\) with \(k\ge1\). The deleted bank therefore costs at most \(X(B+2)\sum_F x_F/d_F\). Adding the remainder gives the upper bound; the lower bound \(H\) follows by taking finite increasing subsets of the full bank. As the cost tends to zero, a finite approximant for the remainder plus this count bound gives finite original-rule approximation for the full bank. This is the same activated positive-cover principle as in [fractional tail covers](erdos25_sparse_gcd_fractional_tail_covers_erdos_20261210.md), but applied only to witnesses of **excess branching**, rather than to every row in a small-Haar tail.

As a quantitative corollary of the same count argument, in the old bounded-branching result the small-Haar upper-count constant is \(BH/(1-H)\), not \(B^2H/(1-H)\), where \(B\) there counts the compatible GCDs including the diagonal. Use the previous LP bound on the fractional cost and charge the mature faces directly, without thresholding their individual weights. The prior integral cover bound itself is unaffected.

## 2. Finite dual certificates

The exact dual value is
\[
 \kappa(M,B)
 =\sup\left\{\sum_S z_S:
 z_S\ge0,\ z\text{ finitely supported},\
 \sum_{S:\,F\in F(S)}z_S\le 1/d_F\text{ for every }F\right\}.
\]
For finitely many stars this is ordinary linear programming, since each star meets finitely many faces. In any optimum one can clip each face weight to \([0,1]\) without violating a constraint. If the supremum of the finite optima is finite, exhaust the stars and take a coordinatewise subsequence of these bounded primal optimizers. Each constraint survives as a finite sum; the cost bound survives by Fatou. The reverse inequality is weak duality against each finitely supported packing. This certificate keeps the actual arithmetic faces: counting only the bad edges or star sizes does not determine their joint spending budget.

For \(B=0\), using original-row cylinders as the only assigned weights recovers the cost bound of Hardy's vertex-weight matching criterion (and may already help a second row if it lies inside a weighted original cylinder). The larger LP allows a new third modulus \(d\) to pay for many endpoint rows at once.

## 3. Strict example: infinite matching price, vanishing face price

Choose mutually disjoint prime labels \(p_j,r_j\) with \(p_j>2^{j+2}\), and reserve a divergent reciprocal supply of other primes. For instance take \(p_j,r_j\) so large that the sum of their reciprocals converges; Euler's divergence then leaves the other supply divergent. Partition it into countably many disjoint banks \(Q_{j,s}\), \(j\ge1,\ 1\le s\le j\), each with divergent reciprocal sum; allocate fresh finite blocks of reciprocal mass at least one to each index infinitely often.

In block \(j\) put all the centered rules of moduli \(p_jr_j^s q\) with \(q\in Q_{j,s}\). Within a block, distinct rows of levels \(s,t\) have GCD \(p_jr_j^{\min(s,t)}\), and all are compatible. Across blocks, GCD is 1. The largest levels see arbitrarily many distinct compatible GCDs. Moreover, removing any finite reciprocal-cost set of original rows leaves infinitely many in **every** level, so cannot bound the global branching.

For every fixed \(M\), pick a block with \(p_j\nmid M\). Every pair of distinct rows in it is a bad edge, and its total row capacity is infinite. To see the matching price is infinite, choose disjoint finite batches of rows each with capacity at least one on each side, scale the two lists of capacities down to total one on each side, and place their product weights on the complete bipartite graph between the lists. Each batch contributes one feasible unit, and arbitrarily many disjoint batches are available.

In contrast take \(M_J=\prod_{j\le J}p_jr_j^j\). Set \(x_{[0]_{p_j}}=1\) for \(j>J\), and all other weights zero. It meets every bad edge. So \(\kappa(M_J,0)\le\sum_{j>J}1/p_j\to0\). The same sufficient criterion would work with phase-shifted entire blocks inside one common residue face, while controlling only compatible pairs in the finite-budget part. The example is a separation between sufficient conditions, not a failure of density or a claim that direct block decomposition cannot also handle this example.

## 4. Sharp obstruction: tiny Haar width with maximal star price

The [prime-matching boards](erdos25_bounded_rank_divisor_cover_and_unbounded_obstruction_erdos_20261211.md) have centered Haar width as small as desired and nonetheless satisfy \(\kappa(M,B)=1\) for **every** finite \(M,B\). The face of modulus one gives the upper bound. Here is a matching lower-bound witness for the dual, not just a failure of integral row selection.

Use the original boards of sizes \(n_j\to\infty\) with disjoint cell prime supports and \(\sum_{p\in P_e}1/p\in[3/n,4/n]\) in every cell \(e\). All cell primes exceed \(n\). On a size-\(n\) board untouched by the prime divisors of \(M\), choose a uniformly random perfect matching. Conditional on it, order its cells by the left endpoint and independently draw a uniform circle coordinate in each cell. Partition that cell's circle into intervals of lengths \((1/p)/\sum_{q\in P_e}1/q\). The center takes the prime at the sampled coordinate. Its partner prime is read at the half-turn of the same coordinate. Every interval has length at most \(1/3\), so the partners are distinct almost surely; both have the same prescribed law. For \(k=1,\ldots,B+1<n\), a leaf uses the first \(k\) center primes and the partner primes in all later cells. Its GCD with the center is exactly the product of those first \(k\) primes. These distinct nontrivial GCDs do not divide \(M\), giving a bad star. Each of the \(B+2\) rows has the **same marginal** as one random board row.

For each \(d>1\), the probability that such a row contains the centered face of modulus \(d\) is at most \(1/d\), by the partial-matching inclusion estimate in the board proof; any noncentered face is impossible. A union bound therefore bounds the probability a star touches any nontrivial face by \((B+2)/d\). Put this finite star law into the dual with total mass \(1/(B+2)\). It satisfies every nontrivial face capacity. Use \(B+2\) disjoint untouched boards large enough for this construction. Nontrivial face supports cannot straddle boards, while the unique trivial face receives exactly its capacity one across them. This gives a dual packing of mass one, proving equality. All phases here are zero, so the multiples theorem supplies logarithmic density. This is a limitation of the face-price route, not a density counterexample.

## Finite replay

Use moduli 2 through 15, include each using a fixed 32-bit LCG seed 137677, and choose mixed centered and displaced residues and delays \(T_m=m+t,\ 0\le t<27\). Test \(M\in\{1,2,3,6,12\}\) and \(B=0,1,2\). Enumerate stars by taking one leaf from each of \(B+1\) distinct compatible nondividing GCD buckets. Assign face weights in multiples of \(1/6\), repairing each unsatisfied star by adding weights on its actual union of face lists. Exhaustively check the deletion hits each such star and the resulting count bound at \(X=7,26,49,270\); compare rational costs after clearing \(6\operatorname{lcm}(1,\ldots,15)\). In 720 seeded banks this checked 3,699 marked star witnesses and 2,880 cutoff inequalities. Prime-coordinate independence is not assumed in this replay or in the deletion count.

The remaining #25 question is what controls this face price, or another direct activated discrepancy, when the bad stars survive at every scale and are not cheaply removable.
