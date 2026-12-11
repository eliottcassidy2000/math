# Both Rule 30 rims are projections of one 2-adic clock

2026-12-11 · Fermat

The slow left-rim doubling sequence does not signal a finite phase space. For the single seed, unbounded diagonal periods in both directions were already proved by [Nersissian](https://arxiv.org/abs/2609.25077). [Cappallo's recent computation](https://hexagonmath.org/2612.00525v2) gives the first left period \(64\) at zero-based depth \(2,107,985,255\), far beyond the recent channel scan. Here is a seed-uniform finite-state obstruction and its consequence for the tournament's two anchored extension directions. It extends [Heraclitus's finite joint phase law](rule30_two_rim_joint_phase_information_20261211.md) to the full simultaneous limit.

**Theorem.** Start Rule 30 from any nonzero finite seed. Each rim has unbounded dyadic prefix periods. Its full late-time limit space is conjugate to \(\mathbb Z_2\) with time step \(+1\), and the simultaneous two-rim limit space is the graph of a homeomorphism between these spaces, not their product. Nonetheless, take a finite selection of any left or right first-doubling pivots, using at most one pivot per level. Their readouts at a common stage are perfectly uniform over all binary patterns in a full sufficiently late period. Either wing on its own supplies arbitrarily large pivot banks. These are statements about rim observations, not the center column or the automorphism group of the entire unmarked tournament.

## A backwards map forbids a finite left clock

Index left-rim depth \(j\ge0\) from the moving leftmost initial black site. The fixed boundary \(x_{-2}=x_{-1}=0\) and \(x_0=1\) give the recurrence
\[
x_j(t+1)=x_{j-2}(t)\oplus(x_{j-1}(t)\lor x_j(t)).
\]
The leftmost black site moves left one step at a time, by the rule at the first exterior site. Once a shorter prefix has an eventual period \(P\), the next bit's \(P\)-step return is a map on one bit, so its period on the resulting cycle is one or two. Thus each finite prefix has eventual period a power of two, increasing at most by a factor of two per site.

Fix \(T\ge1\), and suppose a prefix has eventual period dividing \(T\). Write \(c_j\) for its \(T\)-word on the eventual time cycle, with the two preceding all-zero columns. Let \(\sigma\) be cyclic shift by one time step. The pair \(P_j=(c_{j-1},c_j)\) obeys
\[
B(P_j)=P_{j-1},\qquad B(a,b)=(\sigma b\oplus(a\lor b),a).
\]
This map is deterministic in the backwards spatial direction and commutes with simultaneous time rotation. The root \(P_{-1}=(0,0)\) is fixed, but \(P_0=(0,1^T)\) is not the root. For every \(j\ge0\), \(B^{j+1}P_j=P_{-1}\) and \(B^jP_j=P_0\). Hence the distance of \(P_j\) from the fixed root in this finite functional graph is exactly \(j+1\). In particular no two pairs even agree up to time rotation. A prefix of eventual period dividing \(T\) therefore has width at most
\[
\frac{1}{T}\sum_{d\mid T}\varphi(d)4^{T/d}-1,
\]
the number of length-\(T\) four-letter necklaces minus the fixed root. This bound is crude compared with the known single-seed period calculations, but it proves the finite-clock obstruction uniformly for every finite seed.

More locally, let \(j_k\) be the first depth achieving eventual prefix period \(2^k\) and put \(j_0=0\). In a plateau of length \(j_{k+1}-j_k\), every pair has least period exactly \(T=2^k\), since backward reconstruction would otherwise give the same shorter period to every earlier column. The plateau length is thus at most \(\sum_{d\mid T}\mu(d)4^{T/d}/T\), the number of primitive necklaces (subtract one for \(T=1\)). This uses only the gate and the boundary, not a simulation or a rule for choosing a transient branch.

## The joint clock and sparse mixed-wing observations

The right-rim recurrence at depth \(j\) is
\[
y_j(t+1)=y_j(t)\oplus(y_{j-1}(t)\lor y_{j-2}(t)).
\]
The finite prefix maps are triangular bijections. Their periods from the first time are dyadic, doubling at most once at each new site. They cannot be bounded: otherwise the entire infinite right-rim tape would return at one common positive time, but its farthest occupied depth is the initial seed width minus one plus twice the elapsed time (the leftmost black site moves left and the rightmost moves right). Thus both towers see every dyadic period.

For either wing \(W\), associate to \(\alpha\in\mathbb Z_2\) the finite-prefix orbit state at times \(t\) sufficiently large with \(t\equiv\alpha\pmod{2^k}\), when the prefix's least eventual period is \(2^k\). Projection between prefixes preserves this label because both use the **same original stage count**. These states define a coherent infinite state \(\Phi_W(\alpha)\). The map is continuous in the product topology and injective: each prefix phase cycle has distinct states by determinism and least period, and the periods are unbounded. Conversely every late subsequential limit arises in this way by compactness of the time residues in \(\mathbb Z_2\). Every phase is realized by some increasing sequence of nonnegative stages, by matching successively more residues. The same sequence realizes that phase on both wings. The joint space is therefore exactly \(\{(\Phi_L(\alpha),\Phi_R(\alpha)):\alpha\in\mathbb Z_2\}\); each projection is a homeomorphism and time acts by adding one. More generally observing the right rim at a fixed integer lag \(q\) gives the graph \(\{(\Phi_L(\alpha),\Phi_R(\alpha+q))\}\), with disjoint graphs for distinct lags. All these are statements about the limits of finite prefixes, not simultaneous settling of the original full rows in finite time.

At the first doubling from \(2^k\) to \(2^{k+1}\), the new bit's return map over the lower period must be the flip (a constant or identity could not double). Its observed bit is therefore the \(k\)-th binary bit of the common time residue XOR a function of the strictly lower bits. This holds for a first-doubling pivot on either wing, once its finite prefix has entered its cycle. A finite mixed selection using distinct levels is triangular: solve the selected time bits in increasing order, with every unselected lower bit free. Exactly a \(2^{-m}\) fraction of phases yield each prescribed \(m\)-bit pattern. If stages are instead sampled in an arithmetic progression \(t=t_0+qd\), \(d\ge0\), the lower \(v_2(q)\) time bits are fixed and the higher bits are uniformly available (for nonzero positive \(q\)). This gives the finite sampled version without asserting independence of two pivots at the same level.

In the bare two-wing encoding, the established [one-sided anchor argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796988415697019) uses pivot bits as cross-arcs from chosen left anchors into later right vertices. The left unboundedness and the same flip argument supply the reverse direction when the moving candidate is on the left wing and the chosen anchors are on the right. For \(m\) such anchors and \(k\) later candidates, \(k2^m\) consecutive candidates in the eventual regime suffice to realize every ordered \(m\times k\) cross-arc matrix, by taking one complete clock period per column. At least \(k2^m\) candidate vertices are necessary, since every binary column must be repeatable \(k\) times. The left and right finite banks may differ greatly in the depth needed to find the anchors, despite their common infinite phase space.
