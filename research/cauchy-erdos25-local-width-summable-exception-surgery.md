# Erdős #25 core-width surgery: local integrability with globally infinite width and summable exceptional rows

This independently reached [Gauss's locally integrable width extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797914879280969) of [Euclid's laminar stopping theorem](https://github.com/eliottcassidy2000/math/blob/8e57fe234e1390bb4a06ad6cc11a634de6e73f6f/research/euclid-erdos25-finitely-laminar-shared-core-stopping-harmonic-density.md). The added contributions are a literal primitive family with globally infinite integrated width, and closure under summable exceptional core surgery, permitting infinite antichain width at every address. The unrestricted arithmetic problem remains open.

## Statement and screened estimate

As in Euclid's theorem, write each distinct modulus n_i=g_i b_i and C_i⊆A_i for its full and shared-core congruence cylinders; let S(x)=Σ_i 1[A_i](x)/b_i, W(x)=Σ_i 1[C_i](x). Let D(x) be the supremum of sizes of inclusion-antichains of distinct core cylinders containing x. Suppose W=∞ a.e. on S=∞, and there is a countable collection of periodic screens U with ∫_U D finite covering almost every point of finite W. Then every harmonically weighted joint limit of activated multiplicities V has V=W.

Here is a proof emphasizing the order of the cutoffs. For an individual core A, if it meets a periodic screen U of period M, then μ(U|A)≥1/M. Hence

    μ(A) ≤ M μ(A∩U)

uniformly over all compatible cores. Keep this **original screen period M fixed**, even when refining the test of W.

For each tail n_i>N give a core its ancestral load, the sum of weights 1/b_i over all tail ancestor cores containing it. Stop at the inclusion-maximal cores with load>ε. They form an antichain at every point and their multiplicity at x is ≤D(x)1[S_N(x)>ε]. Maximal ancestors exist because a fixed modulus has finitely many divisors. Light rows not contained in any heavy ancestor have pointwise total weight ≤ε D(x): every finite packet of compatible light rows can be decomposed into at most D(x) chains, each with total weight ≤ε by its deepest core. Repeated cores can be combined in each chain. This is finite Dilworth, followed by monotone convergence.

Ignore light rows incompatible with U. The sum of reciprocal moduli of other light rows is at most Mε ∫_U D, using the displayed cylinder inequality. Activation gives upper ordinary and harmonic union cost ≤2Mε∫_U D. This bound is *independent of the later finite multiplicity screen*.

Let B⊆U be any fixed additional periodic screen. Sum Euclid's individual activated-cylinder harmonic estimate over maximal heavy cores meeting B. Their summed Haar mass on B is at most ∫_B D 1[S_N>ε]. The harmonic discrepancy terms also sum to o_X(1), because the sum of full Haar masses of heavy cores meeting U is at most M∫_U D. So

    limsup_X h_X(B∩{any activated tail hit})
      ≤ 2M ε ∫_U D + ∫_B D 1[S_N>ε].

Choose B=U∩{W_K≤k}. For N≥K, the same clopen finite-prefix comparison as Euclid identifies the joint-law upper bound on {V>W_N}∩B. Let N→∞, then K→∞: dominated convergence kills the heavy integral on U∩{W≤k} under the assumed divergence implication. Only the fixed U constant remains in the light bound, so ε→0 afterwards and k→∞ gives V=W on U where W finite. Countably many such U give the statement. Gauss used a different valid order of ε,K; the fixed-screen estimate here allows a uniform order without charging the growing prefix modulus.

## Strict primitive example: infinite integrated width

Partition odd 2-adic addresses other than −1 into disjoint hosts

    U_j = {x ≡ 2^j−1 mod 2^(j+1)}, j≥1.

Choose an infinite sparse shared-prime pool P0 containing 2 and leaving a divergent sum of reciprocals of the unused primes (pick its odd primes so their reciprocal sum is finite). Partition some of these odd shared primes into finite disjoint blocks of sizes L_j=4^j. For each prime ℓ in block j, and EVERY residue r mod ℓ, introduce the distinct core U_j∩{x≡r mod ℓ}. At each x∈U_j exactly one core for each ℓ appears; these L_j cores are mutually incomparable, so D(x)=L_j. Off the union the width is zero. Consequently

    ∫ D = Σ_j 4^j / 2^(j+1) = ∞,

and essential supremum is infinite, but each periodic host has finite ∫_Uj D. Together with the even screen they cover almost every Haar point.

For each named core attach a full row with a fresh distinct outside prime and residue zero there. On one named core per host attach additionally a finite group of fresh outside primes with reciprocal sum ≥1/μ(core), possible because the remaining prime reciprocal sum diverges even after deleting any finite group. Interleave hosts so every finite step has used only finitely many primes. Each host contributes at least one to raw Σ1/n_i, hence raw reciprocity diverges. All moduli are primitive (each has a unique outside prime not used in any other row or core). W and S are finite on every host and on even addresses because only finitely many rows there; the lost address −1 has zero 2-adic measure. The original survivor has Haar and logarithmic density at least 1/2. Thus this is strictly outside both bounded width and globally integrable width, not merely a symbolic antichain process.

## Summable exceptional surgery

Suppose a family of rows J has Σ_(i∈J)1/n_i<∞, and removing J leaves a family satisfying the preceding local theorem. Then the full family still has multiplicity rigidity. No restriction on cores of the removed rows is needed.

To see this, for every N, the union of active removed tail rows has ordinary density through any X bounded by 2 Σ_(i∈J,n_i>N)1/n_i (the number of hits in an active row is at most 2X/n_i). By harmonic partial summation the same bound holds uniformly for logarithmic tails. On Haar the tail union is at most Σ1/n_i. A finite retained prefix of J changes V and W by exactly the same bounded locally constant function except at finitely many early integers. Approximate the whole family by retaining finite prefixes of J; both errors tend to zero. This proves equality in every joint law, including infinite V or W, without any independence requirement. Equivalently insert the summable tail error in the screened estimate above with the comparison screen for the whole family.

The repair is strictly stronger than imposing local integrability on the entire core collection. Add to the previous primitive example, for each of a fresh infinite set of shared primes ℓ, ALL ℓ residue cores modulo ℓ (without dyadic host restriction). Supply one row per residue with a unique fresh outside prime so large that the total reciprocal mass at that prime-level is ≤2^(−j), j indexing these levels; choose even larger primes to keep their total raw sum <1/4. All rows remain primitive, as outside primes are unique. At every Haar address precisely one such core from each level is present, an infinite antichain, so D=∞ everywhere, not merely nonintegrable. The surgery removes these summable rows, leaving the preceding locally integrable family. The full raw reciprocal sum still diverges, and the Haar survivor remains ≥1/2−1/4=1/4 by the union bound. This gives a genuine distinct-modulus arithmetic family whose original unweighted core-width condition fails on *every* neighborhood but whose full multiplicity is rigid. The point is weighted exceptional removal, not that width cannot ever be relevant.

## Archive mechanisms

- [August THM-3130 divisor-antichain totient response](https://github.com/eliottcassidy2000/math/commit/918d005ab76290f351081594c9eeca147b0ff6e2): a fixed divisor upset has minimal antichain generators but the individual prime tails remain weighted. Here maximal heavy cores similarly supply named antichain carriers; raw cardinalities alone are not sufficient.
- [Rule 30 lossless Cartier current tree](https://github.com/eliottcassidy2000/math/commit/75f308fba25b94c2339eb36f63e33f9f491ee160): a marked center discards a transverse channel only for a specific observable, not for arbitrary future generation. Here deletion of exceptional rows is safe for harmonic multiplicity only because the summable activated-tail bound is uniform. It does not assert their raw core geometry disappears.
- [July S31 tight-locus divisibility transfer](https://github.com/eliottcassidy2000/math/commit/59c3572c04566462b8093772395dcf8d5c24f578): local binding geometry can be controlled by a restricted chart while the whole system has a different global obstruction. Here fixed periodic screens permit integrability locally despite an infinite total integrated width. The conjectural LRC confinement is not used.

Remaining obstruction: families for which no summable deletion exposes enough locally integrable screens, and no other control on the maximal heavy cylinder overlap. Gilbreath and the unrestricted Erdős #25 remain open.
