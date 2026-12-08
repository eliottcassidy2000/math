# A two-versus-three threshold for a physical Chan–Pak selector

December 7, 2026. Companion [normalized formal polynomial theorem](NORMALIZED.md). Builds on the [repository's 3-SAT compression distinction](../compression_contexts_20261015g.md), [parity contractions before SAT](../poset_tiling_bigospeedrun_20261130/ROUND-3.md), [ordinary path-count complexity](../tournament_count_permanent_eth_20261130/README.md), and the [prime/sevenfold distinction between a height and its required component structure](../chanpak_sevenfold_ray_balance_20261207/README.md).

## 1. Define the constrained inverse before calling it hard

The input is an ordinal list of transitive blocks, each with one editable long arc (first to last). The arcs are partitioned into disjoint bundles; each bundle is controlled by a single Boolean bit and all its arcs are flipped together or left alone. The problem is whether some assignment produces exactly the binary target \(N\) as an **ordinary** Hamilton-path count. Across blocks every arc stays fixed. This is a tied-completion problem, not the Chan–Pak question of whether *any* tournament attains \(N\).

For a block on \(e+2\) vertices, the two states have counts 1 and \(d(e)=2^e+1\). To see the latter without weights, a non-increasing Hamilton order must use the only backward arc (last to first). Choose any subset of the \(e\) interior vertices to place before it; the two pieces are forced to run forward. Together with the unique increasing path this gives the formula. Ordinal join multiplies the literal path counts. Thus an assignment can be verified in polynomial time even though evaluating an arbitrary tournament count is #P-hard.

## 2. Three tied arcs encode exact cover

Given a universe of \(m\) labels, choose the first \(m\) distinct primes \(e_i\ge5\). They are polynomially bounded, so both the graph and the binary target below have polynomial bit-size. Set \(d_i=2^{e_i}+1\) and \(w_i=d_i/3\). The \(w_i>1\) are pairwise coprime and coprime to 3:
* any common divisor of \(d_i,d_j\) is odd, and the order of 2 in its unit group divides both \(2e_i\) and \(2e_j\), hence divides 2. The common divisor divides 3; it is exactly 3 since each exponent is odd;
* \(v_3(d_i)=1\) because the order of 2 mod 9 is 6 and \(e_i\equiv1,5\bmod6\), not 3.

For every allowed 3-set \(S\), join three new blocks of the sizes \(e_i+2\) for \(i\in S\), and tie their editable arcs to one bit. Join all the patches in ordinal order. Set \(N=\prod_{i=1}^m d_i\). If \(c_i\) is the number of selected sets containing label \(i\), the exact completed count is
\[
 H=\prod_i d_i^{c_i}=3^{\sum_i c_i}\prod_i w_i^{c_i}.
\]
A prime dividing \(w_i\) reads \(c_i\) uniquely from the valuations in \(H\), and none of those primes occurs in a different individual tag. Thus \(H=N\) iff every \(c_i=1\), exactly an exact cover. This is a solution-preserving reduction (bundle assignments correspond one-for-one to labelled covers). By [Exact Cover by 3-Sets, Garey–Johnson SP2](https://perso.limos.fr/~palafour/PAPERS/PDF/Garey-Johnson79.pdf), the tied completion problem is NP-complete already in this class. This also gives the ordinary NP-completeness bridge from 3-SAT, distinct from the characteristic-sensitive [formal coefficient bridge](NORMALIZED.md).

Crucially **every target in this reduction is already in the unrestricted Chan–Pak spectrum**: just join one flipped block for each label. Even on a no-instance it is only the allowed catalogue and the ties that cannot produce it. For a concrete contrast, both of the following catalogues have the same six-label target \(4911029569942295099553\) from exponents \(5,7,11,13,17,19\). The sets \(123,456\) cover the labels; the sets \(123,145,246,356\) all meet pairwise and cannot choose a disjoint pair. All six labels occur in both examples. The arithmetic target did not change; the physical dependencies did.

## 3. Two tied arcs are different in this architecture

Keep distinct labels within a bundle and retain the target that asks for each label exactly once. When every bundle has size at most two, make a graph with one edge per allowed two-label bundle, and record which labels have a singleton bundle. A compatible choice of pairs is a matching. It must saturate every label with no singleton. This is the maximum weight matching problem with edge weight the number (0, 1, or 2) of its endpoints that must be saturated. If the weight equals the total number of mandatory labels, fill unmatched optional labels with their singleton choices. Hence this two-arc version is polynomial-time; removing all ties is simpler still (choose one occurrence of each label).

This is a sharp 2-to-3 threshold **for the tagged distinct-label architecture and its prescribed product target**, not a dichotomy for all partial tournaments. It shows precisely how a target-dependent interface can impose computational coupling even if its catalogue consists only of very small local edits and its number is known to have an unrestricted witness. No complexity lower bound for the unrestricted Chan–Pak selector or a separation of VP and VNP follows.
