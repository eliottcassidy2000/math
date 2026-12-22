# Erdős #25: Boolean tail guard composition and a single last-hit pressure

This extends [Littlewood's rigid-guard composition](https://github.com/eliottcassidy2000/math/blob/dccff9c27212b14212ff67b2ce727684836b0b72/research/littlewood-erdos25-rigid-guard-composition-nonsummable-hosts.md). We can avoid finite guard multiplicity altogether, require only ordinary union-density certificates for guard banks, and use different simultaneous Boolean guard tests for different tail cutoffs. A single scalar on the **last hit index** is also equivalent to full multiplicity rigidity of a given arithmetic system, not merely the original union-density statement.

## 1. Boolean algebra of certified guard events

A guard bank consists of countably many compatible or incompatible named congruence cylinders, each activated at its modulus or later (locally finite rows by activation cutoff). Let U be its Haar union and Y(n) its activated union indicator. Call this bank union-rigid if h_X(Y)->mu(U). No full multiplicity claim is required.

For any joint harmonic subsequential limit of x=n in profinite space and Y, the limiting bit is >= each finite-prefix union indicator: after a finite activation cutoff the whole prefix is read. Hence Y>=1_U almost surely. Equality of the scalar expectations forces Y=1_U almost surely. The same argument applies simultaneously to a countable list of union-rigid guard banks by taking one joint subsequential refinement. In particular every finite Boolean combination of these bits has precisely the corresponding Haar logarithmic density, on every fixed periodic screen; no independence of the banks is assumed.

## 2. Tail and multi-threshold guards

Order the original physical rows once and for all. Write W_N(x) for the first N Haar count, W for total Haar count, and V(n) for the total activated integer count. (An ordering by modulus is convenient, not required.) For each (N,k) choose a FINITE Boolean formula of bits from countably many union-rigid guard banks; write F_(N,k) for the resulting Haar event and F^act_(N,k) for the same formula on activated guard bits at n. Suppose the actual pointwise implication holds for all sufficiently large n:

    V(n) − V_N(n) >= k   ==>   F^act_(N,k)(n).

The physical check may, for example, use several containing divisor cylinders per block. Each must already be activated when used. Different cutoffs may employ entirely different banks and formulas. Then for every subsequential harmonic joint law nu and every k>=1,

    nu{W finite, V−W>=k, x in B}
      <= mu(B intersect {W finite} intersect intersection_N F_(N,k))

for every measurable B. Consequently if the right-hand side at k=1 vanishes for B=all addresses, the original family has full multiplicity rigidity. More generally summing the bound over k controls the mean extra multiplicity; multiplying successive threshold masses by geometric weights controls its soft-pressure transform on the finite-W sector. No summability of raw guard multiplicity is needed.

**Proof.** Refine the subsequence jointly with all guard bits and x,V. On each finite level W_N, the physical comparison V>=W_N+k is clopen on the compactified integer count and locally constant address. For large n, V_N(n)=W_N(n). Thus the displayed implication holds in the joint limit; its Boolean conclusion equals 1_F by section 1. On W finite and V−W>=k it holds for every N. This proves the subset relation and bound; Haar first marginal gives its right side. In particular if a sequence of guards has mu(F_(N,1) intersect {W finite})->0 that suffices, but it is not necessary: the common intersection can be null even if every individual guard event is large.

There is a block version matching Littlewood's composition. Partition into individually multiplicity-rigid blocks. Use finite block prefixes rather than finite row prefixes in the implication, refining jointly with their count variables. On W finite, each prefix count is finite and equals its actual Haar count, so exactly the same passage applies. A block may have infinitely many different guard cylinders; it is enough that its physical hits imply the activated union of these guards, that guard unions outside each finite block prefix are union-rigid, and that at almost every finite-W address only finitely many blocks have any true guard. Infinitely many *within-block* guard hits cause no problem. Another special case permits several simultaneous guard hierarchies: each physical block hit implies all of its named guard banks, so it suffices that at least one hierarchy is locally finite on each finite-W point. One need not select a single global hierarchy.

## 3. Last-hit pressure equivalence for one physical family

Let J(n) be the maximum ordinal index of any activated physical hit at integer n (zero for no hit). Let J_H(x) be the supremum of indices of true Haar hits, an element of N_0 union infinity. For finite W, J_H is a finite maximum; for W=infinity, J_H=infinity.

For a fixed 0<rho<1, the following statements are equivalent:
- Full harmonic multiplicity rigidity V=W.
- Last-hit rigidity: every joint subsequential law has J=J_H.
- The **single scalar pressure identity** h_X(rho^J) -> integral rho^(J_H) dmu, with rho^infinity=0.
- The activated union of every physical tail (indices >N) has exact logarithmic density equal to its Haar union mass.

For a proof take any joint limit of x,V,J. Prefix comparison gives J>=J_H. On the event {J_H<=N}, if J>N, then at n large the first N hit count is exactly W_N(n) and at least one additional hit exists, so V>=W_N+1 in the limit. Conversely if V>W_N, then J>N. The implications are clopen for fixed N, and hold simultaneously. On W finite choose N=J_H, hence

    {V>W, W finite} = {J>J_H, W finite}.

At infinite W both V and J are already infinite; equality of V or J there is automatic. Because rho^J is continuous on compactified integers and rho^J<=rho^J_H, equality of the averaged pressures forces equality almost surely. The remaining equivalence follows from testing {J>N}, a clopen event, for each N (again use one-sided J>=J_H). Therefore the entire family-specific multiplicity law can be certified by exact union densities of tails alone, or their single geometrically weighted average. In fact
    1−rho^J = (1−rho) sum_(N>=0) rho^N 1[J>N].
This weighted series is uniformly convergent, so the scalar is literally a last-hit tail-union pressure.

A quantitative bound holds within any joint limit. If delta = integral rho^(J_H)−rho^J dnu, then
    nu(W finite,V>W,J_H<=K) <= delta / ((1−rho)rho^K).
This follows because a one-step increase in the last index costs at least (1−rho)rho^K on that event. The remaining potential mismatch is contained in the deterministic Haar tail {W finite,J_H>K}. Unlike the annealed witness-count pressure, this probes the actual last active row, not the multiplicity magnitude. This is a new equivalent reduction, not a proof that the scalar equality always holds.

## 4. Concrete multi-guard arithmetic illustration

Choose disjoint odd dyadic hosts H_j with sum of masses at most 1/2. Above each host choose infinitely many fresh odd primes t with divergent reciprocal sum; assign a guard H_j intersect {x=0 mod t}. Each block guard union fills its host Haar almost surely, by conditional Borel-Cantelli, and has exact logarithmic density of the host by approximation with finite guard prefixes. For each host choose a finite nonempty physical block whose rows imply named guards in that host, with activation-safe divisor periods and all distinct actual moduli. Using sufficiently many private prime multiples of the first chosen guard, make each physical block's raw reciprocal sum at least one (every block finite). Then W is finite everywhere, because hosts are disjoint and blocks finite, while the total guard multiplicity is infinite almost everywhere on each host.

For the tail beyond the first m physical blocks, the union of guards in hosts j>m has exact logarithmic density equal to the corresponding host union: the upper bound follows from activated disjoint host estimates and the lower bound by finite prefixes of guards. At every address at most one host block has any true guard, so the block-union theorem applies, despite infinite count in that block's guard bank. This arithmetic example is also compressible to the summable host bank; it demonstrates the strictly weaker *hypothesis on these named guard banks*, not an intrinsic exclusion of every alternate decomposition.

## Three old mechanisms

- [October S71 Penrose conjunction guards](https://github.com/eliottcassidy2000/math/blob/e219c26c8730f4f59f8ad836c8abbb2848dbd85a/05-knowledge/results/session71_dissection_norm_alignment_20261026/README.md) retains legal marked placements for actual Boolean conjunctions instead of fitting marginal correlations. The joint guard algebra similarly matches each named activated bit to its true Haar event before taking conjunctions.
- [December saturated Boolean splitting index](https://github.com/eliottcassidy2000/math/blob/b96d25a3417584f8bd92eca13e7a8b1d3a56f3da/research/absolute-shtuka-boolean-splitting-minimum-index-and-dual-repair.md) uses actual adapted ordered prefixes rather than charging every pairwise link independently. The last-hit pressure likewise uses a nested physical prefix; no Smith-index formula is imported.
- [December last-exit tree traffic lattice](https://github.com/eliottcassidy2000/math/blob/726a298825adba229c213b7847b43723106f2da2/05-knowledge/results/hadamard_perron_run_exact_traffic_endpoint_lattice_20261212.md) keeps the named terminal exit that certifies the full trail, rather than only a marginal traffic total. Here the last active index detects any escaped multiplicity exactly under prefix stabilization, even though it does not numerically determine the number of hits on its own.

The guard transfer, quantitative last-hit pressure, and equivalence are unconditional. The actual unrestricted scalar convergence needed for Erdős #25 remains open.
