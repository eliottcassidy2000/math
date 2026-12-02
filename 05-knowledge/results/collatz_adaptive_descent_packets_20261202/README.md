# An adaptive descent tree with exact exception packets

2026-12-02. Exact packet bound and finite replay, not a proof of Collatz. This is a forward companion to the [inverse inheritance obstruction](../collatz_hereditary_inverse_signatures_20261202/README.md) and uses the [ordered SCC binary state](../collatz_scc_tournament_rewrite_20261202/README.md). The parity-cylinder bijection and coefficient stopping time are classical: [Terras](https://w3.impa.br/~goncalves/collatznotesv7.pdf), [Lagarias's survey, Theorem C](https://web.williams.edu/Mathematics/sjmiller/public_html/355Sp24/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf). The point here is an explicit per-node choice between splitting, proving a bulk descent, and passing on a small near-return packet.

## Read one new bit only while it matters

Use shortcut T(n)=n/2 (even), (3n+1)/2 (odd). After k parity probes, the surviving cylinder is n=x+Mq, M=2^k, 0≤x<M, and T^k(n)=(An+B)/M, where A=3^s and s is the number of odd steps. Write y=T^k(x) using T(0)=0. From n=x+Mq we have T^k(n)=y+Aq. Since A is odd, the next parity is y+q mod 2. The fresh bit d of q gives the child representative x+dM. Replace M by 2M; replace (A,B) by (A,B) or (3A,3B+M) according to that parity. This is a local rule on the exposed boundary of the binary word, with an exact affine register. Reading from the low end matches the forced SCC order in the tournament representation.

If A≥M, this prefix does not certify a drop. Split the cylinder and keep working. At the first A<M, put D=M−A. Every integer in the cylinder with n>B/D descends, and only those do at this step. Peel that entire infinite tail off with a single certificate, independent of its upper bits. Keep just the positive exceptions n≥2 (if any), namely n in the cylinder with n≤floor(B/D). All earlier prefixes on that branch had coefficient ≥1, so this test does not miss a drop at an earlier step. One can separately simulate an exception or look for a verified lower landing state. Do not simply discard it on the basis of the new coefficient.

## First-crossing exceptions are few and nearly return

For k the first coefficient crossing and odd steps at 0-indexed times t_1<...<t_s, the affine intercept is
\[
 B=\sum_{j=1}^s3^{s-j}2^{t_j}.
\]
Just before the j-th odd step there have been j−1 odds. The absence of an earlier crossing (and equality at the empty prefix) gives 2^{t_j}≤3^{j−1}. Hence B≤s3^{s−1}. If s>0 then B/M<s/3. For an exception at positive n,
\[
0\le \delta=T^k(n)-n=(B-Dn)/M<s/3,
\qquad Dn=B-M\delta.
\]
Along the cylinder, a stride of M in n changes δ by −D. Therefore there are at most ceil(s/(3D)) exceptions in this entire leaf, all below sM/(3D), and their landing integers are within fewer than s/3 above the respective starts. For s=0 there are none. In particular whenever D≥s/3 and s>0 there is at most one. The alternative enumeration runs over 0≤δ<s/3 with Mδ≡B mod D, checks n=(B−Mδ)/D is at least 2, and checks its actual leaf residue. This is a finite near-return problem, not a claim that δ=0 or δ>0 is impossible.

This isolates two different targets:

1. A never-crossing branch must be excluded **for positive integer roots n≥2**, not for arbitrary 2-adic residues. The all-odd path already gives an infinite 2-adic branch (root −1).
2. Even when a coefficient crossing occurs, all exceptional near-returns must be certified separately, unless their absence is proved. For example n=1 has a coefficient crossing after OE, but no strict drop. Excluding 1 in the desired statement is essential.

No uniform depth suffices: n=2^k−1 has k successive odd steps in the shortcut map, all increasing. Nor does a density argument close target 1: active depth-k cylinders require at least k log_3 2 odd steps, so standard binomial bounds give exponentially decreasing density, but cannot exclude an individual positive integer. The adaptive proof should choose between the bulk branch and the near-return branch explicitly, instead of requiring either a universal deadline or an exact description of every future history.

## Finite check

Run node replay.js. Through depth 29 the prefix tree has 1,166,059 first-crossing leaves and 6,385,637 active residues mod 2^29. The first-crossing leaves have **zero exceptions for n≥2** at these depths (including arbitrarily large representatives of each leaf, by the exact affine cutoff). The replay checks the integer cutoff at each leaf, checks conservation under each split, and detects n=1 separately. The finite result is a check of the stopping-time-equality property over those leaves, not a new claim of all-depth stopping-time equality.
