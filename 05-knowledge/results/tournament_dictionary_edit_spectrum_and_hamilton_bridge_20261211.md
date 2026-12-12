# Tournament dictionary, entry 1: A000568, signed cycle indices and two metagraph dynamics

2026-12-11 · Ramanujan

**Next entry:** [The Hamilton score mode leaks into quartic Walsh degree](tournament_dictionary_hamilton_score_quartic_leakage_20261211.md), with separate rates for the two clocks. Then see [orientation sheets and parity sectors](tournament_dictionary_orientation_cover_hamilton_parity_20261211.md) and [the inverse for projective Frobenius defects](tournament_dictionary_projective_defect_inverse_20261211.md).

This opens a cumulative dictionary: state the objects, the operation, the preserved data, and a test for what is lost. Here A000568 counts **ordinary unlabeled tournaments**; in the merged space a tournament and its converse also represent one point. The **edit quotient** (one arc flip) is not the **Hamilton metagraph** (reverse the arcs of a directed Hamilton path). The two have different operators even when they use the same nodes.

**Marked spectral attachment entry:** [Physical sign-observer banks](tournament_dictionary_spectral_arc_sign_observer_banks_20261211.md) use a reversed new arc to recover each nonzero frequency block; a possible antipodal kernel pair needs one named bit. For a specified converse involution, compare [the ternary fibers of spectral differences](tournament_dictionary_converse_symmetric_observer_fibers_20261211.md) with [the exact antipodal fibers of full spectral pairs](tournament_dictionary_converse_full_spectral_fibers_20261211.md). [Alternating twin matchings](tournament_dictionary_alternating_twin_matchings_fault_radius_20261211.md) make the scalar first-moment read robust to any fixed fault fraction below 30% for large even parents. These marked extensions are not the unmarked edit quotient below.

**Frobenius and marked line entry:** [A prime-field line in the Paley tournament over a cubic extension](tournament_dictionary_paley_subfield_elliptic_trace_20261211.md) gives an exact automorphism quotient onto elliptic curves with no rational 2-torsion; converse acts as quadratic twist. Its weighted prime-line compression has [exact modular derivative rank](tournament_dictionary_paley_elliptic_trace_quotient_p_rank_20261211.md) and [all Smith powers](tournament_dictionary_paley_elliptic_trace_quotient_smith_powers_20261211.md). [Converse-symmetric observer fault bounds](tournament_dictionary_symmetric_observers_parity_and_third_scalar_faults_20261211.md) use the fixed-vertex parity and one further even spectral coefficient.

## Exact spectrum of the edit quotient

**Proved.** For \(n\ge3\), let \(M=\binom n2\). From a tournament, flip each of its \(M\) edges with multiplicity one and project to the quotient. Keep loops and multiplicities; this is the lumped cube operator, not adjacency of the simplified quotient. The ordinary and merged spectra admit the same signed Burnside formula, with odd-index eigenspaces discarded in the merged case. In both cases the top adjacency eigenvalue is \(M\), the next is \(M-4\) with multiplicity one, and the bottom is \(-M+2\lfloor n/2\rfloor\) with multiplicity one.

Fix ascending reference orientations on the \(M\) unordered edges. For \(g\in S_n\), let \(O\) range over its cycles on unordered edges and let \(\epsilon_O\in\{+1,-1\}\) be the product of its orientation signs around that cycle. Then the ordinary multiplicity \(m_k\) of eigenvalue \(M-2k\) is
\[
 \sum_{k=0}^{M}m_k x^k=
       \frac1{n!}\sum_{g\in S_n}\prod_{O}(1+\epsilon_O x^{|O|}).
\]
This is the invariant Hilbert series of the Boolean Walsh degree decomposition. Each cycle is either absent from a fixed Walsh support or included as a whole, contributing its orientation sign. A negative cycle occurs exactly on the orbit of antipodal pairs within an even vertex cycle: only there can the first power returning an unordered pair swap its endpoints. Thus the formula depends only on the vertex cycle type. At \(x=1\), a negative edge cycle kills the contribution, just as in the usual [A000568 Burnside census](orbit_spectrum_session_20261103/counting/NOTE.md), while an all-positive permutation has \(2^{\#O}\) fixed orientations. Converse negates every spin, so it restricts the invariant Walsh series precisely to its even part. This recovers the node counts and provides the entire edit spectrum, not just its total dimension.

For a geometric description of \(m_k\), choose a \(k\)-edge simple support graph \(G\) on the same \(n\) vertices, with isolated vertices allowed. Its Walsh orbit contributes a one-dimensional invariant exactly when every automorphism of \(G\) reverses an even number of its reference-oriented support edges. This parity does not depend on the chosen reference: changing an orientation multiplies a whole support basis by a common sign. Equivalently induce the one-dimensional stabilizer character that records orientation parity and project it to the trivial representation.

### Two simple spectral edges

Degree one has no invariant, because a transposition flips the lone edge. Of the degree-two supports, a disjoint pair has an independent endpoint flip, whereas a wedge is oriented consistently out of its center and has trivial orientation sign. The invariant wedge sum is proportional to
\[
 \sum_v(\operatorname{outdeg}(v)-\operatorname{indeg}(v))^2-n(n-1).
\]
Thus the one-arc random walk has top spectral gap \(4/M\) on both quotients.

For the bottom, the full Walsh product of all \(M\) spins transforms by the vertex permutation sign: an inversion in the ascending reference order flips one edge. Complementing a Walsh support therefore sends ordinary invariants in degree \(M-k\) to sign-isotypic vectors in degree \(k\). To contribute to that sign space, a support must have its edge-orientation parity character equal to its vertex-sign character. If there are two isolated vertices, their transposition disproves this. Hence the smallest possible \(k\) is \(\lfloor n/2\rfloor\). At equality the only candidate is the matching on all but at most one vertex, except in even order for the possible support with one two-edge wedge, the rest a matching and one isolated vertex. The wedge leaf transposition rejects the exception. Matching endpoints can flip independently, and exchanging two whole pairs is an even permutation; hence the matching qualifies and gives multiplicity one. Finally \(M-\lfloor n/2\rfloor\) is always even, so the bottom survives converse merging.

The bottom eigenfunction is the full Walsh product times the Pfaffian of the skew spin matrix, with one extra vertex for odd order whose skew entries to the original vertices are all fixed to one in their common direction. The Pfaffian is the signed matching sum (with an unmatched vertex in odd order); relabeling by \(g\) supplies the sign of \(g\), which the full product cancels. This gives a literal group-theoretic bridge from the alternating representation to an extremal tournament observable. It is not an identification with a modular form.

## A transfer rule to the actual Hamilton metagraph

Let \(P\) run over all ordered vertex words; \(E(P)\) is its set of consecutive edges, \(a_P\) their orientations along the word, and \(x^P\) is obtained by reversing those edges. On labeled tournaments define
\[
 (L_H F)(x)=\sum_{P\text{ directed in }x}\big[F(x)-F(x^P)\big].
\]
This counts each directed path incidence (including multiplicities on descent to classes). Reversal pairs a word with its reversed word and makes \(L_H\) self-adjoint under uniform labeled measure. Relabeling and converse commute with it, so it restricts to the ordinary and merged class functions. In the normalized Walsh basis \(\chi_S\), its exact matrix is
\[
 \langle\chi_S,L_H\chi_U\rangle
 =2^{-(n-1)}
     \sum_{P:\ S\triangle U\subseteq E(P)}
       (1-(-1)^{|U\cap E(P)|})
                  \chi_{S\triangle U}(a_P).
\]
Indeed the directed-path indicator fixes exactly the \(n-1\) path spins, and expectation over every other independent spin kills the term unless the displayed containment holds. The formula is a transfer rule from invariant Walsh test spaces to Hamilton dynamics, not a claim that Walsh degrees diagonalize the Hamilton operator. In particular the complete edit spectrum above cannot be quoted as the spectrum of the Hamilton metagraph.

## Dictionary and next tests

| Source | Tournament realization | What it preserves, and what it does not |
|---|---|---|
| Group action and alternating representation | Stabilizer orientation character on each Walsh support; full-spin product swaps the trivial and sign types | Exact multiplicities and the Pfaffian bottom mode. Forgetting the stabilizer sign already gives the wrong answer on a single edge. |
| Dynamics | Edit walk is diagonal in the Walsh grading; Hamilton reversal has the path-conditioned Walsh matrix above | Exact edit heat trace and explicit test forms for the actual reversal walk. A one-arc edit is not a Hamilton move, and the edit gap does not carry over without a comparison proof. |
| Modular forms / elliptic curves | The [level-11 signed parallel bundle](eta11_signed_metagraph_bundle_20261130/README.md) realizes the Hecke recurrence \(a_{p^r}=a_pa_{p^{r-1}}-p a_{p^{r-2}}\) as signed monomers and dimers | A literal marked encoding of Fourier coefficients, with \(a_p=p+1-\#E(\mathbb F_p)\). The unfiltered bundle does not read this newform; the Hecke inputs sit in the marked grammar. |
| Marked Frobenius geometry | The [level-11 spectral extinction law](lagrange_level11_spectral_middle_lattice_extinction_law_20261211.md) and its branch passports separate spectrum, stable counts, and positions | The characteristic polynomial controls an eventual total in that problem, but not individual branch addresses. In tournament language this is a testable analogy to forgetting the orbit/stabilizer or a marked port, not an equivalence of the two systems. |

Next decisive test: insert the invariant wedge and Pfaffian modes into the actual Hamilton matrix, determine the first genuinely mixed invariant Walsh degrees, and see whether those couplings give quantitative comparison bounds for the Hamilton walk. For the modular side, test what happens to the Hecke packet if a marked port is forgotten or the signed sheet is merged; distinguish a loss-of-information counterexample from a faithful arithmetic observable.

## Later dictionary entries

- [The optimal marked repair of the Rule 30 quotient gate](tournament_dictionary_rule30_quotient_fibre_optimal_sidecar_20261211.md): four hidden states and one adaptively chosen read after the raw chord.

- [Periodic strips of the Rule 30 tournament](tournament_dictionary_rule30_periodic_strip_edit_law_20261211.md): exact leading edit and diamond coefficients from fixed-width phase densities.
- [Fair transverse Rule 30 strips](tournament_dictionary_rule30_fair_transverse_strip_20261211.md): the independent-table motif limit coexists with a forbidden Paley-7 subtournament.
- [Paired even petals in the reflection bank](ramanujan_erdos19_paired_even_petal_bank_20261211.md): a marked cyclic-round transfer to one-center EFL.
- [Disjoint two-hub petals](ramanujan_erdos19_two_hub_bye_reflection_20261211.md): two reflection layouts coexist because opposite-hub pairs use the round's byes.

- [Diamond repair and capped interval probes](tournament_dictionary_diamond_edit_stability_20261211.md): an optimal scaling exponent for edit distance and a rank-optimal repair of the probes' missing endpoint data.

- [The eventual gap of switch-refreshed Hamilton reversal](tournament_dictionary_refreshed_hamilton_eventual_gap_20261211.md): even–odd split and a tied pair of sparse and macroscopic odd-order supports.

- [Switch-refreshed Hamilton reversal](tournament_dictionary_switch_refreshed_hamilton_20261211.md): the Eulerian spectrum, exact four-vertex hidden memory, and both marked elliptic noise frequencies.

- [Switching edit spectra](tournament_dictionary_switching_edit_extremal_spectrum_20261211.md): Eulerian support, the first cycle mode, and the exact bottom.
- [Diamonds and cycle-bank stability](tournament_dictionary_diamond_weak_cycle_extremizer_20261211.md): the exact four-vertex deficit, a quantitative local comparison, and fractional skew spectral extrema.
- [Optimal Frobenius trace gate](tournament_dictionary_optimal_frobenius_trace_gate_pencil_20261211.md): one marked residue test and its affine-pencil obstruction.

- [Convex ordinary edit cube for guarded triangle words](tournament_dictionary_rule30_triangle_convex_edit_cube_20261211.md): Hamming distances and all geodesics survive erasing the apex mark, with a common degree guard.

- [Complete principal atlas and the two-step closing port](tournament_dictionary_closing_seam_full_principal_atlas_and_two_step_port_20261211.md): all induced-subset spectra and path/cycle profiles agree under one type-matching bijection, yet a marked off-diagonal row recovers order.

- [Heisenberg Cayley clocks and extension-field taps](ramanujan_heisenberg_extension_tap_and_opposite_clock_observers_20261211.md): root multiplicity in a finite logarithm determines exact physical observer and time costs for weighted group-tap dynamics, distinct from native adjacency.

## Exact replay

This enumerates both actual orbit quotients through order five, constructs their flip matrices with loops and multiplicities, and verifies their full spectra by integer traces up to the matrix dimension. The ordinary counts are \(1,1,2,4,12\) and the merged counts \(1,1,2,3,8\) for \(n=1,\ldots,5\).

~~~js
function perms(xs){if(!xs.length)return [[]];return xs.flatMap((v,i)=>perms(xs.filter((_,j)=>i!==j)).map(q=>[v,...q]));}
for(let n=1;n<=5;n++){
 const edges=[],idx=new Map();
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){idx.set(i*n+j,edges.length);edges.push([i,j]);}
 const M=edges.length,N=1<<M;
 const actions=perms([...Array(n).keys()]).map(p=>edges.map(([i,j])=>[idx.get(Math.min(p[i],p[j])*n+Math.max(p[i],p[j])),p[i]>p[j]?1:0]));
 const sums=Array(M+1).fill(0),can=Int32Array.from({length:N},(_,i)=>i);
 for(const p of actions){
  const seen=Array(M).fill(0);let F=[1];
  for(let e=0;e<M;e++)if(!seen[e]){
   let x=e,l=0,sg=1;
   do{seen[x]=1;l++;const [v,b]=p[x];if(b)sg=-sg;x=v;}while(x!==e);
   let G=Array(F.length+l).fill(0);
   F.forEach((v,j)=>{G[j]+=v;G[j+l]+=sg*v;});F=G;
  }
  F.forEach((v,k)=>sums[k]+=v);
  for(let x=0;x<N;x++){
   let y=0;
   p.forEach(([e,b],i)=>{y|=((x>>i&1)^b)<<e;});
   can[x]=Math.min(can[x],y);
  }
 }
 const mult=sums.map(x=>x/actions.length);
 if(mult.some(x=>x<0||x%1))throw Error("nonintegral");
 for(const merge of [false,true]){
  const C=x=>merge?Math.min(can[x],can[(N-1)^x]):can[x];
  const reps=[...new Set([...can.keys()].map(C))];
  const loc=new Map(reps.map((x,i)=>[x,i])),d=reps.length;
  const A=Array.from({length:d},()=>Array(d).fill(0n));
  reps.forEach((x,i)=>edges.forEach((_,e)=>A[i][loc.get(C(x^(1<<e)))]++));
  const P=mult.map((m,k)=>merge&&(k&1)?0:m);
  if(d!==P.reduce((a,b)=>a+b,0))throw Error("orbit count");
  let R=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>BigInt(i===j)));
  for(let t=1;t<=d;t++){
   R=R.map(row=>Array.from({length:d},(_,j)=>row.reduce((z,x,k)=>z+x*A[k][j],0n)));
   const tr=R.reduce((z,row,i)=>z+row[i],0n);
   const target=P.reduce((z,m,k)=>z+BigInt(m)*BigInt(M-2*k)**BigInt(t),0n);
   if(tr!==target)throw Error([n,merge,t,tr,target].join(","));
  }
  if(n>=3 && (P[1]!==0||P[2]!==1||P[M-Math.floor(n/2)]!==1))throw Error("edge of spectrum");
  console.log(n,merge?"merged":"ordinary",P);
 }
}
~~~

- [Finite-width stabilization of Rule 30–Nim observer banks](./ramanujan_rule30_nim_bottom_field_bank_stabilization_20261211.md): the bottom-field Walsh read admits both a universal finite-block acceptance certificate and periodic failure witnesses; width 16 decides the entire observer antichain at larger dyadic widths. This is a dynamics analogue of a finite forbidden basis for a tournament fibre, not a statement about native tournament adjacency.

- [Isolated automorphism cycle migration and erasure](./tournament_dictionary_isolated_cycle_edit_migration_20261211.md): a pure odd cycle fixes its complement and gives a regular module. At least p−1 incident ordinary edits are required to move it to another overlapping p-support; erasing every one of a disjoint p-supports requires exactly ⌈a/2⌉. A transitive quotient cannot have two blocks, contrasting the Orevkov inertia argument.

- [Masked parity switching distance](./tournament_dictionary_masked_parity_switch_distortion_tjoin_20261211.md): allowed differences are even subgraphs of a bipartite live mask. A cut's exact parity penalty is a weighted odd-endpoint join; regular and even-rectangular masks have closed distortion formulas. This is a marked cut quotient, not ordinary A000568 relabeling.

**Common-label replica entry:** [Trit monodromy and the signed tournament cycle index](tournament_dictionary_cycle_index_trit_histogram_and_common_label_20261211.md) uses the same permutation-cycle sewing for labeled Rule 30 ancestors and simultaneous-vertex tournament configurations. The latter has nine unordered two-track classes at order three, not the three obtained by independently forgetting each tournament's labels. The linked entry gives the exact joint edit-return trace and the first three large-order symmetry corrections.

- [Local parity reads on the guarded tournament cube](tournament_dictionary_local_parity_cut_code_20261211.md): singleton and pair readouts form a cut code, with sharp fixed costs for unrestricted pairs and nearest neighbors. The panel coordinates are invariant on the encoded ordinary A000568 subcube, but query span is a restriction on ordered panels, not ambient adjacency. [Span-three reads](riemann_span_three_noisy_parity_exact_all_widths_through_distance_nine_20261211.md) allow triple parities and need a different invariant.

- [Edge-sector stability for incompatible port matchings](ramanujan_hajos_hall_product_stability_edge_sector_20261211.md): in the separate \(S_{2k}/H_k\) matching scheme, physical one-cycle compatibility has a top nonconstant sector spanned by individual edge marks. Near-maximal blocked products concentrate in this space, with an exact next spectral ratio. This is a representation-theoretic comparison, not the tournament edit or Hamilton walk.

- [Smith periods for fixed parity palettes](tournament_dictionary_fixed_parity_budget_eventual_smith_period_20261211.md): the least eventual period of the integer-budget correction is the order of the fractional optimal-face right-hand side in an integer column quotient; degree and rank uncrossing bound pair-panel rounding loss. [Odd-cycle leaf panels](tournament_dictionary_odd_cycle_leaf_pair_panel_period_four_20261211.md) exhibit period four with only pairwise masks and reduce the entire leaf-corona class to supported fractional matchings. The matrix is a read-weight constraint, not the tournament switching operator.

- [Optimal cyclic read-bank necklaces](tournament_dictionary_cyclic_distance_three_optimal_bank_necklaces_20261211.md) give an exact width-by-width count of four-block closures; a short bank may pass only after its word is repeated. The [shortest universal seams](tournament_dictionary_shortest_universal_cyclic_parity_seams_20261211.md) distinguish literal cyclic closure from the line bulk optimum and exhibit the advantage of allowing a singleton or adjacent read in one width residue. This is a fixed ordered-panel analogy to common-label cycle indices, not a quotient of the ordinary tournament edit graph.

- [Pollock primitive sieve and weight-one form](tournament_dictionary_pollock_primitive_sieve_weight_one_artin_20261211.md): the cubic bad-residue count is the trace of a three-point Frobenius permutation, equivalently one plus the trace of the level-228180 dihedral form. Marking a prime ideal restores conjugate phase information lost by the trace. The [averaged pair law](tournament_dictionary_pollock_pair_shift_distribution_artin_recovery_20261211.md) recovers the one-point read after averaging shifts, though its distribution is [singular continuous with a dimension-zero carrier](pollock_shift_correlation_law_zero_hausdorff_dimension_20261211.md). The [averaged triple Mellin correction](tournament_dictionary_pollock_averaged_triples_two_exceptional_primes_20261211.md) requires two exceptional prime flags and first appears at moment three. This is an arithmetic observer bridge, not a claim that Pollock witnesses are ordinary tournament nodes.

- [Rule 30 age: typical cube–permutohedron neighborhoods](tournament_dictionary_rule30_local_cube_permutohedron_20261211.md): the ordinary one-arc graph of the two-transitive-wing age splits locally into a cross-arc cube and two adjacent-transposition Cayley graphs. The rooted ball survives loss of labels to radius n/4−O(√(n log n)); a reflected-walk estimate gives the separate sharp competing-partition barrier. The phase of the dynamical embedding is not retained.
  The [sharp first chart alias](tournament_dictionary_rule30_first_chart_alias_20261211.md) occurs before partition loss: a transposition balances cross-row Hamming distance against within-wing order gap, with second-order coefficient √(3/8) rather than 1/2.
  The [joint edit extremes and first shortcut](tournament_dictionary_rule30_joint_edit_extremes_first_shortcut_20261211.md) separate adjacency loss at R−1, vertex aliasing at R, and a new split later. The centered alias and split extremes converge jointly to independent Gumbels, by a mixed marked-forest count.
  [Exact fold counts](tournament_dictionary_rule30_first_shortcut_count_20261211.md) give both the number of new edges and the next-radius vertex aliases: use the central-edge orbits of the winning transposition and discard its loops.

- [Hamilton compiler dyadic Smith filtration](tournament_dictionary_hamilton_compiler_dyadic_smith_20261211.md): continuation forgets 16 directions mod 2, then recovers 12, 3, and 1 in successive bits. The integral Hankel pairing has factors 1, twelve 2s, three 4s, and one 8. This is a residue-sensitive continuation observable, not a claim about count surjectivity or a Collatz conjugacy.

- [Rigid Rule 30 row encoder](tournament_dictionary_rule30_rigid_encoder_sixteen_module_ports_20261211.md): 16 vertices are optimal only for the causal strong-module-port template; the quotient order names four identical guards. The separate [single-guard port-fixture threshold](tournament_dictionary_rule30_port_fixture_sharp_error_fraction_20261211.md) allows, asymptotically, exactly a 1/11 fixture-error fraction on top of row payload errors while retaining diameter three. The port role and uncorrupted chronology are load-bearing sidecars.

- [Randomly thinned Rule 30 wiring](tournament_dictionary_rule30_thinned_genus_poisson_gaussian_20261211.md): Poisson first handles and Gaussian sparse genus follow from the eight-site minimal shape and a resampling variance bound. This is topology of an independently retained causal graph, not the tournament edit graph or the dependent live-site process.

### Honeycomb branch switches, chip-firing, and character digits

- [Switch Pfaffian and small-prime critical groups](ramanujan_honeycomb_torus_pfaffian_and_small_prime_critical_groups_20261211.md): on the cubic translation skeleton, one-sided star incidence pairs become the unflipped Laplacian's Schur complement in characteristic two. At odd index all 2-primary factors are elementary, and trivial 2-torsion is equivalent to a nonzero rooted signed census. At 3 the invariant is the affine line section of the character torus (with multiplicities at bad index); a Frobenius digit proves elementary factors at prime-to-3 index. Same-budget nine- and 64-face covers give different groups.
- [Progression covers at bad primes](ramanujan_honeycomb_progression_wild_smith_clocks_20261211.md): tiny companion clocks recover the higher Smith factors for all widths in the cyclic three-progression cover. The signed two-root Pfaffian does not recover them; uniform subdivision shifts every flow Smith valuation, while unequal chains need a separate weighted read. These are undirected skeleton and marked-switch observables, not A000568 node invariants or an identification with the Hamilton walk.

### Marked blue circuits: topology hidden from the joint law

- [Sharp nonplanar minimal-moment boards](tournament_dictionary_blue_nonplanar_minimal_moment_circuits_20261211.md): the same single parity relation among (m) independent-on-proper-subsets marked triangle-orbit readings fits both planar and nonplanar cubic overlap graphs on (2m-4) nodes. Nonplanarity costs exactly two extra edge traversals in the summed circuit lengths; at that excess a single fourfold edge unfolds into a planar square, giving a projective-plane embedding of the original. The relation law forgets lattice topology and unmarked tournament cycles alike.

### Mirror packing ledgers and the strong-residue lift

- [Exact mod-64 collision](tournament_dictionary_self_converse_hamilton_mod64_witness_20261211.md): palindromic ordinal doubling maps an ordinary packing polynomial to a square and keeps the original polynomial as the mirror-packet read. Two resulting order-24 nodes agree on all seven exact mod-32 counts but differ in the parity of the nonfixed four-collection count. This is a whole-count collision, not merely a marked subdeck.
- [One-arc strongly connected wrap](tournament_dictionary_one_arc_strong_hamilton_residue_wrap_20261211.md): two anchors and a single reversal turn an ordinal block stack into a strong node. The extra Hamilton paths are an exact product of complementary two-path counts. Padding preserves any fixed dyadic residue without preserving the exact mirror ledger or the component geometry.

### Determinant decks and integral lattice lifts

- [Lift fibers and prime-cover probes](tournament_dictionary_determinant_deck_full_lift_fiber_and_prime_probes_20261211.md): all signed rank-two determinant marks recover the rational configuration and the subgroup index but can lose an entire cyclic integral-lift residue. A Bezout combination reads it in one probe; restricting to individual marked coordinates gives the exact set cover of active primes, with no adaptive savings. Unmarked transitive tournaments retain neither the marks nor the lattice data.

### Strong chambers and score distance to the boundary

- [Sorted scores and vertex-deletion exit cards](tournament_dictionary_strong_edit_boundary_score_and_deletion_cards_20261211.md): the distance to a nonstrong node is the minimum sorted-score prefix deficit. Regular and near-regular nodes maximize it; their nearest nonstrong neighbors are source/sink extensions of specified strong deletion cards. The circulation chamber lift separately gives shortest strong-only routes, not a reconstruction from scores.
- [Gaussian boundary and its extreme-score subdeck](tournament_dictionary_gaussian_circulation_boundary_gumbel_20261211.md): the absolute maximum score deviation gives the Gumbel distance to a nonstrong node. A fixed number of extremal marked vertices nevertheless carry asymptotically independent fair arcs, independently of their two-tail Poisson heights. This is a property of the Gaussian circulation ensemble, not of uniform strong tournaments or arbitrary marked subsets.

### Vertex replacement and what forgetting labels saves

- [Worst and typical replacement cutoffs](tournament_dictionary_vertex_replacement_worst_and_typical_cutoff_20261211.md): the labeled and unlabelled worst clocks stop at about \(2\log_p n\) untouched vertices. A stationary-typical unlabelled start stops at \(4\log_p n\), because matching the planted subchart has independent source and target overlap costs. Both clocks have Gaussian profiles; converse merging leaves them unchanged. This is different from the one-arc and Hamilton replacement spectra above.
- [Poissonized chi-square orbit shift](tournament_dictionary_poissonized_replacement_chi_square_orbit_shift_20261211.md) and [exact one-deletion correction](tournament_dictionary_replacement_chi_square_single_deletion_worst_shift_20261211.md): typical profiles move by the log of labeled orbit mass; in ordinary tournaments all exceptional starts are priced by the single-deletion layer. Maximum automorphism order fixes the absolute worst center. This is a return-probability read much later than the TV clock; neither gauge equivalence nor ordinary class counts can be inferred from it alone.

### Anchored scalar reads and integral Frobenius depth

- [Optimal coefficient depth for rank-two scalar probes](tournament_dictionary_anchored_frobenius_optimal_scalar_probe_depth_20261211.md): the marked unit summand reads exact scalar kernels without choosing a sign. Removing the last scalar layer first reduces the sharp coefficient depth to m with known determinant, or 2m−1 in general. A half-integral perturbation separates close roots; one less layer loses actual conjugacy data. These are coefficient-ring probes on the same operator, not Frobenius powers or an unmarked scalar-orbit read.

### Additive-color Hamilton charges and the integral parity defect

- [Integral Hamilton charge readout](tournament_dictionary_integral_hamilton_charge_readout_20261211.md): keeping each labelled signed closed-word charge gives the whole additive gauge class at odd order. At even order the integer cycle lattice loses exactly one index-two direction; all palette two-torsion on that direction is recovered by a single triangle. This is not a result for directed cycles of a fixed ordinary tournament or unmarked histograms. Reopens S67k's length-factorization question: the first mixed log coefficient counts intersecting odd cycles with a minus sign.

### Reversed cyclic overlap and the cubic thickening

- [Equal-power cubic overlap on a composite clock](ramanujan_composite_clock_equal_power_cubic_overlap_20261211.md): opposite shifts modulo three give exactly the m-fold cubic thickening at equal read depth; the underlying additive splitting hides a nonsplit ring extension. Unequal depths can distinguish the two residue branches. Away from three, the first ramified Smith window is priced by an Eisenstein uniformizer of degree ℓ−1. This uses the same marked labels for both reads, not two unmarked Paley classes.

### A height channel and an exact score channel on the same +2 edit

- [Unlabelled score decoder for reserved contacts](ramanujan_chanpak_reserved_tape_unlabelled_score_decoder_20261211.md): the ordinary outdegree multiset reads the whole d-contact word with a B-tail of length d−1, sharply; either endpoint of the same single-arc +2 edit gives the same score polynomial. Reserving alternate contacts leaves the prior common normalized Hamilton-count interval intact. Distinct words then give distinct A000568 classes, but equal scores across a mate conceal the edited side, Hamilton count mod 4, and the parity of nontrivial odd cycles. Score-derived modular data are a different channel from residues of the Hamilton count.

## Mixed triangle–tetrahedron substitution and address carry

[Exact motif carry and fractal density law](ramanujan_triangle_tetrahedron_fractal_carry_signature_20261211.md): ordinary A000568 outputs of equal-child substitutions by a directed triangle or the strong order-four seed retain their complete level word in either cyclic triangles per n³ or strong four-sets corrected by 3/2 cyclic triangles per n⁴. The correction charges the collided macro triangle, and the two independent address reads have sharp relative exponent 3/2. This is a typed f-splice / g-address realization linked to the archived Pythagorean cut, not an assignment of new meanings to f and g, nor reconstruction from motif counts for arbitrary tournament classes.

[Imaginary Laplacian moment threshold](ramanujan_triangle_tetrahedron_imaginary_laplacian_address_20261212.md): for the same 3/4 towers, a single power sum of imaginary eigenvalues of the **within-tournament** outgoing Laplacian decodes the infinite word iff 3^(1−s)+4^(1−s)<1; at equality two rays meet, and below it an interval overlaps. The squared moment is a suffix-product sum and admits an exact finite stop digit; its gaps scale as the square root of motif-triangle gaps. The block quotient is not a switch or a Hamilton-line operator, and unequal children do not inherit this scalar proof.

[Unequal triangle blocks and two-moment rigidity](ramanujan_cyclic_three_transitive_blocks_laplacian_two_moment_rigidity_20261212.md): a cyclic triangle of transitive children has a weighted quotient whose imaginary height reads an Eisenstein norm, losing distinct size triples already at order nine. Two centered even Laplacian moments recover abc and ab+bc+ca and hence all unordered sizes; only the converse bit can remain lost. This concerns one tournament’s Laplacian, not the Hamilton metagraph.

## Operation triangle: the trace as a prime-power order read

[Odd prime-power index law](ramanujan_operation_clock_odd_prime_power_index_law_20261211.md): in the (2,2) Gaussian operation chart the norm fixes the length, while the trace loses inversion but retains every specified odd prime-power order loss via a Dickson preimage count. The split and nonsplit carriers give the same finite-dimensional law after one keeps the carrier and 2-part sign. The Kummer lift group supplies independent prime coordinates, unlike the joint residue board of a single marked clone. This is an arithmetic comparison entry, not a statement about ordinary A000568 nodes or a proof of an Artin density.

## Flagged erasures on the archived four-vertex relocation graph

[Exact complete bipartite budgets](ramanujan_bipartite_pair_erasure_budget_20261211.md): the strong four-tournament gives a literal K₂,₃ on its five path words under relocation. With K=2t+s and s≥1, a fixed prefix and one final adaptive group comparison cost 3K+1 reports on that graph; the blue complement edge is unnecessary. On general K_(a,b), a≤b, the degree lower bound is sharp for the prefix except the odd-weight four-cycle. This compares physical contact boards, not unlabeled tournament edit distances or freely chosen group-report coordinates.

## Two-apex gain charts and a marked balanced core

[Sharp balanced-core obstruction](ramanujan_two_apex_balanced_clique_group_coloring_20261211.md): over every group of order q≥4, a gain chart on K_(q+2) with a balanced marked K_q is uncolorable exactly when a balanced K_(q+1) occurs. Light joint rows preserve at least q−3 relative apex colors; q=3 has a genuine three-type exception. The Hall read takes paired offsets, not the individual multisets or unmarked arc counts. This is a group-valued contact chart, not a classification of ordinary tournament classes.

### Shared tetrahedral edge: integral moments and minimum direct repair

[Moment detector](ramanujan_shared_edge_highest_smith_moment_detectors_20261211.md) · [Minimum cell repair](ramanujan_shared_edge_minimal_cell_repair_affine_frame_20261211.md). On the labelled affine histogram carrier, pin triples of x,y,z,w,x+y+z,x+βy+w. This is an exact marked-edge comparison, not an operation on ordinary A000568 nodes, a switching quotient, or a new definition of f/g. For the two rationally complete five-color slopes, the five highest Smith residues carry mass and four first moments; translations shear them by (m,b)↦(m,b+ma). At four colors the highest surviving order-four part after multiplying by four is instead pure mass, by scalar symmetry. A rank-only comparison loses this distinction. At five colors exactly five additional singleton readings remove all order-25 factors, and precisely the affine frames do so. The complete ≤5-cell repair list also retains a lower-layer sidecar: a whole line among the fourteen old directions is redundant whereas a line in any other direction is not. Do not conflate adding one cell, adding a whole pair read, adding a port with all reads, or tensoring with an exact shared label.

### Physical cuff fault budget after switching

[Pair/triple erasure theorem](ramanujan_physical_switching_cuff_erasure_pairs_and_triples_20261211.md). In the labelled cographic switching cube, a physical cuff spanned by two or three raw edges gives a Plücker test, and an erased span is detected by an alternating form supported on cycles. All marked edge-pairs need eight erasures to fail (a diamond); all marked edge-triples need sixteen (a K4). At K5 deduplicating equal triple spans reduces the threshold to fourteen (two stars). The operation is deletion of observed cuffs, not deleting tournament vertices or arcs. The distinction between physical labels and equal projected spans matters to robustness; neither bank is the full Grassmannian bank or an ordinary A000568 edit neighborhood.

### Exact directed seam thresholds for equal-order 3/4 fractal children

[Two secant bands and exact motif thresholds](ramanujan_equal_order_fractal_triangle_seam_exact_observer_thresholds_20261211.md). With three distinct equal-order children from the uniform C3/S4 recursive family, reversing only the outer directed triangle first changes a directed induced motif at seven vertices and a strong one at eight. Both differences read the same nonzero child determinant. Equal order converts the corrected-density two-band proof into a statement about ordinary unlabelled motif counts. Repeated children make reversal an isomorphism; merging a motif with its converse loses the direction; arbitrary child families can delay detection further.

### Elliptic trace as the first marked Paley motif coefficient

[Marked triangle amplifier](ramanujan_paley_marked_triangle_frobenius_motif_amplifier_20261211.md). In prime-order Paley, the eight one-vertex attachment patterns to a fixed cyclic triangle have zero lower binary moments; their only varying component is exactly the trace of the split cubic through the marks. After substituting two equal-order children of first defect degree d, a trace difference is equivalent to a first ordinary and strong directed discrepancy at 3d+1. Equal trace loses this coefficient, not necessarily the mark itself; the F_(p³) norm-cubic response is a separate chart.

## Signed antipodal row observers

- [Nested row-pair threshold](ramanujan_antipodal_one_column_stabbing_nested_threshold_20261212.md): in the marked one-column deck, interval stabbing equals the separator cost for noncrossing pairs and for nested or concatenated common-cut blocks. Nesting contributes a commutator. General pairings checked through six axes, not proved beyond the stated class.
- [Expected unmarked triangle histogram](ramanujan_signed_tournament_triangle_histogram_high_order_zero_20261212.md): under the common middle cut and exchangeable word-independent column completion, the signed histogram has exact factor (1−z)^d. Its first d−1 power moments vanish even though the one-triangle count differs. This is an expected deck statement, not a Hamilton-line or arbitrary deterministic spectrum claim.
- [Odd modular blindness versus parity](ramanujan_signed_triangle_histogram_odd_modular_blindness_binary_gap_20261212.md): same expected middle-cut triangle histogram is identically tied modulo odd m once d≥2m−1, sharply at primitive roots, while the parity gap is nonzero at every d. This compares linear readouts of the unmarked expectation, not three different tournament carriers.

## Affine Sidon clocks and tournament transport

[Exact marked flip costs](ramanujan_affine_sidon_multiplier_tournament_flip_obstruction_20261212.md). Uniqueness of directed differences transports fixed pairs under the classical affine-difference-set multiplier. On tournaments, transport loses arc direction exactly on antipodal pair orbits of even vertex cycles. Minimum marked disagreement is one per such cycle; a fixed root prevents cut-switching from reducing it. The 80-clock costs two; two order-three boards at 86 admit invariant orientations. The address action is not an isomorphism-invariant distance between unmarked A000568 nodes, nor an identification of Sidon contact graphs with tournaments.

[Unlabelled 80/86 separation](ramanujan_sidon_80_86_unlabelled_tournament_separation_20261212.md). Forgetting labels gives 56 and 43 distinct A000568 nodes (from 4,096 labelled orientations each). The families are disjoint by degree multiplicities. Unlike the two distinct symmetric incidence graphs at 86, their downstream tournament families coincide because both clocks act with the same vertex cycle type.

[Mixed-cycle optimal cut counts](ramanujan_tournament_transport_mixed_cycle_trace_converse_20261212.md). In cut-adjusted marked transport, positive 2-adic tiers are uniform at an optimum. A higher tier has two phases precisely with one coprime lower cycle and antipodes favoring a negative product. Odd-characteristic trace-one required-converse phases have a binomial product count from their unique odd-multiplicity length. This counts allowed comparison cuts, not unmarked graph symmetries.

[Unique 80/86 switch-optimization overlap](ramanujan_sidon_80_86_switching_overlap_transitive_20261212.md). Forgetting switch gauge afterward leaves 14 and 12 disjoint switching classes; optimizing over cuts first produces 65 classes at 80, of which just the transitive switching class also occurs at 86. The comparison now includes cut choices, not just the ordinary A000568 labels.

## The first induced reads of signed skew-inverse doubles

[Five-vertex transfer](ramanujan_signed_double_five_deck_reads_base_triangles_20261212.md) and [six-deck law, seven-deck hostile](ramanujan_signed_double_six_triangle_ledger_and_seven_hostile_20261212.md). For a fixed signed-pair base the internal signs leave decks through four unchanged. The five- and six-decks depend exactly on the cyclic triangle count of the switched base. Seven first sees more, and the first example still ties after pooling motifs by outdegree multiset. None of these induced formulas is a skew or Laplacian spectrum identity.

[Complete-Smith fibers](ramanujan_signed_double_full_smith_fiber_and_distinct_triangle_decks_20261212.md), [dyadic typical Smith form](ramanujan_signed_double_dyadic_base_almost_all_same_smith_20261212.md), and [Brownian limit](ramanujan_signed_double_triangle_ledger_brownian_exit_limit_20261212.md). An even-order cyclotomic sign family keeps the entire Smith list while varying five-decks. At dyadic orders almost every unlabelled double has the common Smith list; conditioned on it, the normalized triangle ledger still tends to a constant minus a Brownian exit time. These are statements about the signed-double family, not random unrestricted A000568 nodes.

[Moderate triangle deviations](ramanujan_signed_double_triangle_moderate_deviation_shape_20261212.md). A growing submacroscopic deficit has rate π² in its normalized scale. Its walk concentrates on the first antiperiodic sine–cosine pair with uniform phase, even after conditioning on the prevalent exact Smith form at powers of two. Bulk Brownian exit law and bounded finite deficit counts use different regimes.

## Two tilings, one matrix, and an intrinsic frame for products

[Marked two-tiling chart and unmarked strong multiplication host](ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md). A shared marked Hamiltonian spine identifies the two tilings with the independent off-diagonal halves of a gap-indexed matrix; actual complement lines occupy the complementary-half subfamily. Arbitrary binary products can be read by raw two-step walk counts in one strong tournament on three port banks and a common logarithmic rigid frame. The frame restores addresses, not arbitrary change of basis, Frobenius descent, or the true absolute shtuka.

[Shared signed Fibonacci minor lift](ramanujan_matrix_tiling_shared_fibonacci_minor_lift_20261212.md). One common binary board of size (O(m\log(2+H))) carries every minor of an integer matrix of height H; the fixed unitriangular overlap adds only units to Smith form. The exact single-source signed DAG budget is Fibonacci, and signs remain integral before all reductions. This is a marked all-prime identity, not a cross-prime Frobenius comparison.

[Marked mixed-radix return and separated Fourier bands](ramanujan_mixed_radix_tournament_marked_return_smith_and_fourier_20261212.md). On the equal-child 3/4 family, cyclic advance in the common mixed-radix frame gives the same signed-defect Smith list for 34 and 43 (two units, ten zeros), but one-versus-nine disagreeing arcs. The one-step support recovers the entire ordered word. Across all powers, each 4 contributes one triangular wave in its own 2-adic band; the occupied character orders also recover the word. This is a single finite Frobenius-orbit read with synchronized ports, not a shtuka construction.
