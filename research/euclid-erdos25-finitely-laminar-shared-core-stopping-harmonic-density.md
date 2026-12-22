# Erdős #25: logarithmic density through arbitrary finitely laminar shared cores

**Proved restricted family, including shared core paths with infinite hits on every Haar point and divergent raw reciprocal sum.** This removes the finite-address/null-boundary requirement of [the masked shared-core theorem](https://github.com/eliottcassidy2000/math/blob/5a5565f1e88ed28cf2b46d114b6aa0f49a7265f1/research/heraclitus-erdos25-activation-masked-summable-shared-core-tests.md) in a different direction. It uses a stopped laminar tree and logarithmic averaging, not total-variation convergence of raw core profiles. The original [problem statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean) remains open without the hypotheses below.

## The theorem

Write each distinct modulus n_i=g_i b_i, and let C_i be its full congruence cylinder, A_i its projection to the congruence modulo g_i. Assume the A_i can be partitioned into a fixed finite number J of laminar families: in each family any two cylinders are nested or disjoint. Equal cylinders are allowed and counted with their row weights. The g_i may grow without bound.

For each family j put S_j(x)=sum_{i in j} 1[A_i](x)/b_i on the common profinite Haar carrier. Write W(x)=sum_i 1[C_i](x). Suppose

    W(x)=infinity almost everywhere on {any S_j(x)=infinity}.

Then for the *activated* count V(n)=sum_{n_i≤n}1[C_i](n), its harmonically weighted joint laws with the profinite address converge to (x,W(x)); in particular the delayed survivor has logarithmic density exactly the Haar survivor measure. Equivalently the full half-pressure gap vanishes, not only the W=0 sector.

A concrete sufficient hypothesis: take g_i to be the entire part of n_i supported on an arbitrary set of shared primes P0, and each prime outside P0 occurs in at most D rows. Conditional on the shared coordinates, outside Haar coordinates are independent. Generalized Hölder for a read-D family gives probability of avoiding any finite set of compatible rows at most product_i(1−1/b_i)^(1/D). If the sum diverges, this product tends to zero on every tail, so infinitely many full hits occur conditionally almost surely. Integrating proves the displayed divergence hypothesis. This includes one unrestricted shared prime, or a core-modulus chain under divisibility, since their congruence cylinders are automatically laminar. For multiple colors it allows finite laminar covers that cross one another.

## 1. A periodic screen is uniformly cheap on activated disjoint cylinders

Write h_X(f)=(sum_{1≤n≤X} f(n)/n)/H_X where H_X is the harmonic sum. Let B be any fixed periodic Boolean screen, period M. For ANY disjoint collection D of congruence cylinders A=a mod g (canonical 0≤a<g),

    h_X(1[B] 1[there exists A in D : n in A and n≥g])
       ≤ μ(B intersect union D) + O(log(2M)/H_X).

The bound is uniform in D, including infinite collections and arbitrary g. To prove it, write n=gk+a for k≥1. The screen along k is periodic with period dividing M and mean beta_A=μ(B intersect A)/μ(A). For a periodic sequence of period ≤M bounded between 0 and 1, partial sums of deviations from its mean are at most M in absolute value. Split sum_k (f(k)−beta_A)/(k+a/g) at M, then use summation by parts: the initial segment costs at most H_M, and the tail O(1). The mean harmonic sum through floor((X−a)/g) is at most H_X. Hence each cylinder contributes at most beta_A/g + O(log(2M)/(g H_X)). Sum: because D is disjoint, sum 1/g≤1. The activation cutoff n≥g is crucial: the unactivated first representative k=0 can have weight arbitrarily larger than 1/g.

## 2. Stop a tail tree at the first excessive ancestral load

Fix N, j, epsilon>0. On the tail n_i>N of family j define S_{j,N} analogously. For each distinct cylinder A in the tail family put

    L(A)=sum_{i in j, n_i>N : A_i includes A} 1/b_i.

Repeated rows sharing the same A are all included. Call a cylinder heavy when L(A)>epsilon. Choose the inclusion-maximal heavy cylinders. They are disjoint, and their union is exactly O_{j,N}={S_{j,N}>epsilon}: if a finite sum of compatible rows exceeds epsilon, laminarity gives a smallest cylinder in the finite packet, whose ancestral load exceeds epsilon. A maximal heavy ancestor exists because supercylinder moduli divide the fixed modulus and there are finitely many. This works even if a cylinder itself carries infinitely many rows, or every branch has infinitely many marked ancestors.

A tail row is light if its cylinder is not contained in a maximal heavy cylinder. The pointwise sum of light weights is at most epsilon everywhere: otherwise the deepest cylinder of a finite compatible light packet would be heavy, a contradiction. Integrating,

    sum_{light i} 1/n_i = integral sum_light 1[A_i]/b_i ≤ epsilon.

For active integers n≤X a row of modulus n_i≤X hits at most X/n_i+1≤2X/n_i integers through X. Thus the light active union has upper ordinary density ≤2epsilon (indeed every finite X has this bound), hence upper logarithmic density ≤2epsilon by partial summation.

If a nonlight row is active at n, a maximal heavy ancestor has modulus g dividing g_i and g≤g_i≤n_i≤n. So the heavy contribution is physically observed by the activation cutoff of its ancestral cylinder. Apply the uniform screened estimate in section 1 to the disjoint heavy ancestors. For every fixed periodic screen B,

    limsup_X h_X(1[B] 1[any activated tail hit after N])
           ≤ 2J epsilon + sum_j μ(B intersect O_{j,N}).

For each j the tail sets O_{j,N} decrease to {S_j=infinity}. No asymptotic CRT approximation of an arbitrary infinite address is needed.

## 3. Full multiplicity identification, not only empty-sector density

Let W_K count the first rows n_i≤K on the Haar carrier. For a fixed integer k≥0 take B={W_K≤k}, a periodic screen. On integers n>N≥K the number of active hits through N agrees with W_N(n), so for every N≥K the preceding bound implies

    ν(V>W_N, W_K≤k)
        ≤ 2J epsilon + sum_j μ(W_K≤k, S_{j,N}>epsilon)

for every subsequential harmonic joint law ν. The comparison event on the compact profinite carrier times N_0∪{∞} is clopen, since W_N and W_K are finite-valued locally constant; the finitely many early activation errors vanish. All such laws have Haar first marginal, and V≥W almost surely by the ordinary finite-prefix comparison.

Let N→∞. The event on the left decreases to {V>W, W_K≤k} (if W=∞ then V=∞ and all events V>W_N may still hold; thus the limit can ALSO include W=V=∞; use the inequality for the smaller event {W finite, V>W, W_K≤k}, which is all we need). Right side tends to 2J epsilon + sum_j μ(W_K≤k,S_j=∞). Let K→∞; the assumed conditional divergence says every latter term tends to zero, since W≤k excludes S_j=∞. Now epsilon→0 and k→∞ yield ν(W<∞,V>W)=0. Thus V=W ν-almost surely, including W=∞. The joint law is unique, so logarithmic survivor density equals Haar survivor mass and all fixed finite count probabilities converge. The same proof applies to every subfamily under bounded outside read, without random thinning assumptions.

A simpler direct proof for survivor density uses B={W_K=0}; the screen bound controls new hits outside every prefix. The full multiplicity argument is stronger and addresses the recent [annealed tail-transform alias](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/erdos25-annealed-tail-transform-and-quenched-alias.md): under these structural hypotheses there is no delayed-extra coupling to reconstruct. Fixed finite translates can also be controlled for survivor indicators by the same harmonic tail bound and a finite union bound (shifting by a fixed integer alters normalized harmonic weights by o(1)).

## 4. Strict example

Let P0={2}. For each depth k≥1 and each of the 2^k residue prefixes choose a different private odd prime, large enough that its reciprocal is ≤2^(−3k−4), and place one row on that shared prefix with outside residue 0. Thus EVERY Haar address has infinitely many true marked 2-primary tests, and no null-trie/finite-address argument applies.

Additionally, in disjoint host cylinders A_j: x≡2^j−1 mod 2^(j+1), j≥1, assign finite disjoint groups of fresh outside primes with reciprocal sum at least 2^(j+1) and at most 2^(j+1)+1 (possible by divergence of the reciprocal-prime sum, excluding the previously chosen finitely many primes at each stage; construct filler and host rows interleaved). Each host's raw reciprocal contribution is at least one; the total diverges. The shared prefixes are laminar and outside read is one. On every even shared address, no host row applies and filler conditional reciprocal sum ≤sum_k 2^(−3k−4); so Haar survivor mass is strictly positive by the union bound, and the theorem proves its full logarithmic density. This shows why replacing the present hypothesis by summable raw reciprocity or almost surely finite shared tests would lose actual instances.

## 5. Fresh archive connections

- [S128 graph-directed Pisot prefixes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session128_triadic_pisot_feedback_20261031/README.md) distinguishes complete named prefix labels from incidence spectra; here nested cylinders, not their bare depth distribution, are indispensable to the first-heavy-crossing stopping rule.
- [S134 authenticated fresh-block migration](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session134_constructive_spectrum_frontier_20261101/README.md) distinguishes a legal source state from a target count; the activated ancestor modulus actually divides its descendant, so the coarse screen remains legal when the original row becomes active.
- [S222 odd-chain addresses and traversal](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session222_tiling_recursions_20261107/README.md) explicitly separates integer magnitude from address traversal. Here the fixed periodic screen must be read with harmonic weights at the true integer values, not by the depth or label of the selected cylinder.

**Remaining barrier:** overlapping nonlaminar core cylinders cannot generally be reduced to a bounded finite number of laminar families; a maximal collection may overlap, so the uniform screen charge and stopped-light proof need replacement. Nor does the theorem establish conditional divergence in arbitrary high-read outside families. This is a restricted arithmetic proof, not unrestricted Erdős #25.
