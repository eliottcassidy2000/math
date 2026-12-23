# Pairwise independent quorum overlaps hide an exact all-cycle Gram spectrum

Session 112/223, [pinned 000008 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000008-threshold-mpc-in-the-head/README.md). The abstract quorum motif is the sole inspiration; no signature or security method studied. Extends preceding independent quorum common-leaf branching theorem into named cycle correlations.

For a full b-ary tree of depth d, choose independent uniform minimal k-of-b certificates C_i, each of size m=k^d on N=b^d leaves. Put V_i=1_(C_i) and Z_ij=|C_i∩C_j|, W_ij=Z_ij/mu^d with mu=k²/b. Every two distinct overlap variables W_ij,W_rs are independent: if disjoint indices obvious; if one shared certificate, condition on it. The automorphism group of the regular rooted tree acts transitively on all minimal certificates, so the distribution of overlap with a fixed certificate is independent of its name; conditional independent overlaps thus remain independent unconditionally.

**Theorem (all simple cycles).** For r>=3 distinct certificates in a named cycle,
 
 E product_(i=1)^r W_(i,i+1)
 = 1 + (b-1) [(b-k)/(k(b-1))]^r sum_(l=0)^(d-1) (b/k^r)^l
 
where r+1=1. The corresponding formula for r=2 is E W_12². In particular every collection on a forest of certificate indices has independent overlaps (remove a leaf by conditional expectation/distribution). The first nontrivial joint discrepancy therefore comes on triangles and survives d→infinity for majority.

## Named covariance spectrum

Set U_i=V_i-(k/b)^d 1, covariance Sigma=E U_i U_i^T. Since each certificate has fixed total size, Sigma kills the all-ones line. Standard nested Haar contrast space at level l=0,...,d-1 consists of vectors supported below a level-l node and constant on each of its b child subtrees, constants summing zero. Its dimension at that level is (b-1)b^l. All these spaces plus the constant line split R^N orthogonally. The covariance kernel depends only on the first divergence level of a pair of leaves, by invariance under rooted tree automorphisms. Thus each Haar contrast space is an eigenspace (sum over same-child coordinates and other-child coordinates yields a scalar; outside the node the contributions cancel).

To compute its eigenvalue, take child constants c_j summing zero. The node is active with probability (k/b)^l; conditional active, exactly k child subtrees are chosen, each contributes deterministically k^(d-l-1) leaves. The covariance of their b occupancy indicators is c0 times the zero-sum projector, where c0=k(b-k)/(b(b-1)) (diagonal k(b-k)/b² and off-diagonal its negative divided by b-1). The norm squared of the Haar vector is b^(d-l-1) sum c_j². Therefore the exact eigenvalue is
 lambda_l=c0 (k/b)^l (k²/b)^(d-l-1).
After division by mu^d this is c0/mu * k^-l. This gives the entire nonzero covariance spectrum, including multiplicities.

## Cycle contraction
Since the centered vectors have coordinate sum zero, Z_ij=mu^d+<U_i,U_j>. Expand the product around a simple cycle. For any nonempty proper edge subset of that cycle, an index occurs exactly once (an endpoint of a path component); independent zero-mean U at this index makes its contribution zero. Only the empty term one and full-cycle term remain. Integrating the independent U_i in the latter gives tr(Sigma^r)/(mu^d)^r by the ordinary repeated matrix trace contraction. Substitute the Haar spectrum to obtain the formula. For the repeated two-edge cycle (variance of one overlap) the expansion directly gives tr(Sigma²).

## Exact ternary/pentagonal separation
At b=3,k=2,r=3, the normalized triangle overlap moment equals 1+(1-(3/8)^d)/20, tending 1.05. At b=5,k=3,r=3 it is 1+(1-(5/27)^d)/44, tending 1+1/44. Compare the previous session: the actual three-way common leaf probability goes to zero in ternary, but to about 0.29962 in pentagonal. Yet the TERNARY system has the larger residual three-pair correlation. Thus jointly correlated edge overlaps cannot be identified with a common physical leaf. This is an exact counterexample to replacing one named triple intersection by its pairwise geometric proxy.

Exact replay: all 27 ordered certificate triples at ternary depth 1 and 19683 at depth 2, normalized triangle moments 1.03125 and 1.04296875, pair joint normalized moment exactly1. The formula is analytic in every b,k,d,r, no stochastic fit.

## Archive roots
- [recursive quorum phase](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-006-recursive-quorum-common-leaf-phase.md): actual common-leaf survival, contrasted with this cycle observable.
- [finite entropy incidence Gram](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-cycle-173-entropy-incidence-gram.md): all pairwise readouts can look benign while a joint trace detects a new invariant.
- [Collatz Petersen pentagonal comparison certificates](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-petersen-pentagon-holonomy-comparison-certificates.md): cycles glue named comparisons; here the r-cycle trace is exactly the first non-factorizing contribution when all lower path tests factor.
- Peer three-child Andrica and #151 tree-port reductions likewise retain a named triple rather than independent edge checks. No claim that these artificial certificate overlaps are actual prime-gap distributions or settle Andrica/#151.
