# Erdős #25: local integrability of crossing width suffices for harmonic rigidity

**Restricted arithmetic theorem.** This extends [Euclid's finitely laminar proof](https://github.com/eliottcassidy2000/math/blob/8e57fe234e1390bb4a06ad6cc11a634de6e73f6f/research/euclid-erdos25-finitely-laminar-shared-core-stopping-harmonic-density.md) and the concurrent bounded addresswise-width argument. The older [integrable crossing-pool theorem](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/erdos25_integrable_crossing_width_erdos_20261210.md) has uniform conditional averages and common-pool restrictions; neither is used here. This gives harmonic rather than natural density under the present assumptions.

## Theorem

For distinct moduli n_i=g_i b_i with full congruence cylinder C_i and containing core projection A_i of modulus g_i, put
    S(x)=Σ_i 1[A_i](x)/b_i, W(x)=Σ_i 1[C_i](x).
Let ω(x) be the inclusion-poset width of the DISTINCT core cylinders containing x (zero if none, possibly infinite). Suppose W=∞ Haar-a.e. on S=∞, and Haar-a.e. finite-W point belongs to some clopen B with ∫_B ω<∞. In particular global ∫ω<∞ suffices, without a uniform pointwise or conditional width bound.

Then every harmonic subsequential law of activated multiplicity V(n)=Σ_(n_i≤n)1[C_i](n) and location has V=W almost surely. Consequently logarithmic survivor density exists and equals the Haar survivor measure.

The conditional divergence condition is fulfilled if g_i is the full part on a chosen shared prime set and every outside prime occurs in at most D rows (the read-D Hölder proof in Euclid). No finite bound on shared prime support is imposed.

## Screened stopping proof

Fix a clopen periodic B of period M with J_B=∫_B ω<∞. For tail n_i>N, stop at inclusion-maximal cylinders A whose ancestor sum L_N(A)=Σ_(i in tail:A_i⊇A)1/b_i exceeds ε. Ancestors of a cylinder are finite as distinct sets since their moduli divide its modulus; hence every heavy cylinder has some maximal heavy ancestor. Unlike the laminar case the maxima may overlap, but at x their multiplicity is at most ω(x).

For each light row (not contained in any heavy maximum), any finite packet of light rows covering x can be partitioned into at most ω(x) chains of distinct cylinders by Dilworth; all repeats at a cylinder belong to that chain. The load along a chain is ≤ε because its deepest member is light. Hence
    Σ_light 1[A_i](x)/b_i ≤ ε ω(x).
The pointwise upper bound is valid also when ω is infinite. Thus Σ_light μ(B∩C_i) need not equal the left integral over B if B reads outside coordinates, but we have the following safe bound. Put B' equal to the union of the residues mod M that lie in B. For any row compatible with B, μ(B∩A_i)≥μ(A_i)/M (by CRT). Then
    Σ_(light,C_i compatible with B) 1/n_i
       ≤ M Σ_light μ(B∩A_i)/b_i ≤ M ε J_B.
For activated n_i≤X a row contributes at most 2X/n_i points; partial summation gives harmonic limsup of these light hits ≤2M ε J_B.

For the heavy maxima compatible with B, Σ_A μ(A)≤M Σ_A μ(B∩A)≤M J_B. Thus Euclid's periodic-screen harmonic estimate for each activated cylinder can be summed even though they overlap. It bounds the limsup heavy contribution by Σ_A μ(B∩A)≤∫_B ω 1[S_N>ε]. Importantly the activation of any contained original row guarantees activation of its heavy ancestor. Combining gives
    limsup_X h_X(1_B·1[any activated tail hit after N])
        ≤ 2M ε J_B + ∫_B ω 1[S_N>ε].
The same estimate with B replaced by B∩{W_K≤k} keeps its own fixed period. First N→∞ for fixed K,k and ε>0, then ε→0 at FIXED K,k (the screen period may grow with K). The heavy integral then is bounded by ∫_(B∩{W_K≤k}) ω 1[S=∞], independently of ε. Only now send K→∞. Dominated convergence, using ∫_Bω finite, kills this integral by the conditional divergence hypothesis. Sending k→∞ yields no escaped multiplicity on B∩{W finite}. The countably many clopen screens with finite width integral cover Haar-a.e. finite-W point by hypothesis; joint laws share Haar location marginal. V≥W from finite-prefix comparison, so V=W everywhere up to null sets. This proves the claim.

## Strict classes

1. Unbounded conditional width with an integrable global width. Take pairwise disjoint odd dyadic host cylinders H_j so thin that μ(H_j)≤2^(−j)/R_j, with R_j→∞. Within each, choose R_j distinct odd primes q_1,...,q_(R_j) from growing initial segments of the odd primes. Let A_(j,i)=H_j∩{x=0 mod q_i}. These are incomparable and meet all together at some Haar points; width is at most R_j on H_j and zero off hosts. Thus ∫ω≤1, while the conditional average on each A_(j,i) is 1+Σ_(l≠i)1/q_l, unbounded. Attach a finite group of fresh private outside primes r with congruence 0 mod r to each core (choose a disjoint infinite reserve of primes for outside and a divergent reciprocal subset of shared odd primes). For one core per host choose enough private primes to contribute ≥1 to Σ1/n_i. Distinct moduli, divergent raw reciprocity, positive surviving mass ≥1/2. Each point sees finitely many core rows, so S finite even without bounded-read Hölder. This is outside any bounded-width or uniform conditional-width theorem.
2. Width two with no finite laminar cover. The Mycielski construction gives finite triangle-free graphs with arbitrarily high chromatic number. On each disjoint odd dyadic host encode one such graph: use a distinct shared prime for every nonedge, require opposite residues at its two endpoints, and give each vertex an additional private-in-the-core prime coordinate. These cylinders are distinct and incomparable; compatibility is EXACTLY adjacency by CRT. A common point therefore meets at most two, but a laminar coloring requires a graph coloring. The same private outside groups give divergent raw reciprocals. This construction emphasizes why global coloring is not the right invariant.
3. Local rather than global integrability. Add to either odd-host example the full even cylinder as an original row and arbitrary nonintegrable-width geometry entirely inside the even region (e.g. on disjoint thin even hosts with many incomparable compatible cylinders, take sufficiently large R_j that Σ μ(H_j) Σ_i 1/q_i diverges). Use full core for the even original row and fresh outside primes for the other rows, preserving distinct moduli. Ensure W=∞ on any S=∞ by bounded outside read, or make all host row batches finite. Outside even, the odd screen satisfies ∫ω finite. To apply the theorem to ALL finite-W points, make W=∞ a.e. on even by adding divergent reciprocal private primes with core cylinder even and independent outside coordinates. Then global width is nonintegrable but every finite-W point lies in the good odd clopen screen. Log density still follows.

Published results are elementary restricted classes, not the unrestricted conjecture.

## Three archival lenses

- [October graph-union context and Mycielski control](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/graph_union_context_20261011d.md) separates local clique information from global palette cost; CRT realizes exactly that gap in the core crossing graph.
- [March S173 metatournament](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/04-computation/metatournament_s173.py) distinguishes reachability order from complete tournament orientation. Here chain decomposition belongs to the inclusion order at one address, not the global crossing graph.
- [March S239 quotient-Bruhat order](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/04-computation/gn_quotientope_bruhat_s239.py) measures width independently of rank or incidence count. Here width is a measurable local budget integrated only on the finite-W screens, not a uniform bound on all possible labels.

The main remaining obstruction is nonintegrable width on the actual finite-W carrier, even locally, or a failure of conditional divergence.
