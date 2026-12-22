# Erdős #25: stopping on effective packet cover loads, not raw reciprocal mass

This combines [Euclid's laminar-core theorem](https://github.com/eliottcassidy2000/math/blob/8e57fe234e1390bb4a06ad6cc11a634de6e73f6f/research/euclid-erdos25-finitely-laminar-shared-core-stopping-harmonic-density.md), [Gauss/Littlewood's local integrable-width extension](https://github.com/eliottcassidy2000/math/blob/957644b79fe5a8bfcb7ee8a8cb464390bd4dda09/research/littlewood-erdos25-local-integrable-width-stopped-harmonic-rigidity.md), and [the earlier fractional coarse-cover transfer](https://github.com/eliottcassidy2000/math/blob/115de613d181ef4e53fb699f9c3c17a2d94caee1/05-knowledge/results/erdos25_sparse_gcd_fractional_tail_covers_erdos_20261210.md). The new result permits failure of the raw conditional divergence hypothesis on a positive-Haar finite-multiplicity sector, including arbitrarily high outside-prime read at the row level.

## The arithmetic theorem

Choose an arbitrary shared prime set P0. Group the distinct modulus rows into **finite packets** j. All rows in packet j have the same shared-core cylinder A_j of modulus g_j supported on P0, and outside congruence cylinders F_ji of modulus b_ji supported on a prime set P_j disjoint from P0. The full row is A_j intersect F_ji, with modulus n_ji=g_j b_ji. Activation is n>=n_ji. Outside primes may occur in arbitrarily many rows, but assume each outside prime is used by at most a fixed D different packets.

Let beta_j be Haar probability that at least one outside cylinder in packet j holds. For a subset of the packet define its cover price by choosing nonnegative fractional weights on containing divisor cylinders (allow modulus one); every retained row is contained in a named list of cover cylinders whose total weight is at least one. The cost is sum of weight divided by divisor modulus. Let lambda_j(N) be the minimum cover cost for rows of packet j with n_ji>N. This is a finite LP (or one may use integral covers). Its price is monotone decreasing in N and zero once the finite packet is exhausted. Assume only a uniform comparison for the **whole packet**:

    lambda_j(0) <= C beta_j   (C independent of j).

No uniform comparison is needed for arbitrary internal tails. Put omega(x)=inclusion-poset width of the distinct cores containing x. Suppose almost every Haar point with finite original multiplicity W lies in a periodic screen B with integral_B omega finite. Then **every harmonic subsequential joint law has V=W almost surely**, with V the activated integer multiplicity. In particular this gives the half-pressure law and logarithmic survivor density for this arithmetic class.

### Why outside packet rather than row read is enough

Conditional on the shared coordinates, each compatible packet union has probability beta_j. Its miss indicator depends only on P_j. By generalized Hölder for read-D packet events, the probability of missing every packet in a finite family is at most product_j (1−beta_j)^(1/D). Therefore, conditional on the shared coordinates, divergence of the sum of compatible beta_j forces infinitely many distinct packets to hit almost surely (apply to every tail). In particular W=infinity almost everywhere on the divergence set.

This remains true without any bound on the number of *rows* inside each packet that use a prime. The full-packet comparison implies that for almost every x with W finite,

    S_0(x)=sum_j 1[A_j](x) lambda_j(0) < infinity.

Since lambda_j(N) decreases to zero for each finite packet, dominated convergence of this pointwise series gives S_N(x)->0 on W finite, for S_N=sum_j 1[A_j] lambda_j(N). The raw conditional reciprocal sum can be infinite there.

### Weighted stopping and physical activation

Fix a periodic screen B of period M and J_B=integral_B omega finite. Apply the local-width stopping proof, now to packet weights lambda_j(N) and distinct cores. A core is heavy if the compatible ancestral packet sum exceeds epsilon. Every maximal heavy ancestor exists since a core has finitely many distinct strict ancestors (their moduli divide its modulus). Maximal heavy cylinders have local multiplicity at most omega and lie inside {S_N>epsilon}. Every active original row belonging to a heavy packet implies that its maximal ancestral core is active, because its modulus divides g_j and hence the actual original modulus. Euclid's screened harmonic estimate and the finite integral of width give

    limsup_X heavy activated tail contribution on B
       <= integral_B omega 1[S_N>epsilon].

For light packets, by Dilworth every finite collection of their distinct cores through x is a union of at most omega(x) nested chains. All weights at repeated cores belong to the same chain. A light chain has ancestor sum <=epsilon at its deepest core, so sum_light 1[A_j] lambda_j(N)<=epsilon omega(x).

For each light packet realize its fractional cover on the actual outside divisor cylinders. Intersect every covering cylinder of outside modulus d with A_j, giving a cylinder of modulus g_j d. Its activation is valid whenever a covered actual row is active, since g_j d divides that row's modulus. Fractional coverage is thus still pointwise at least one at any actual hit. Each compatible periodic screen has mu(B intersect A_j)>=mu(A_j)/M: conditioned on A_j, B is a union of residues modulo a divisor of M. Combined cylinders incompatible with B contribute nothing. Accordingly the total weighted reciprocal face cost on B-compatible light packets is at most

    M sum_light mu(B intersect A_j) lambda_j(N)
       <= M epsilon J_B.

The uniform single-class bound after activation gives upper harmonic tail cost <=2M epsilon J_B (the factor two is more than enough). No rounding to integral covers and no grouping of raw first representatives is needed.

Combining heavy and light estimates gives precisely the screened stopping inequality with S_N based on effective, rather than raw, loads. Apply it on B intersect {W_K<=k} for fixed K,k. Every subsequential harmonic joint law has Haar location marginal and V>=W. On n>N, V>W_N requires a tail hit, so the stopping inequality bounds nu(V>W_N,W_K<=k,x in B). First let N increase to infinity, then let K increase with k fixed: the heavy term vanishes on the finite-W sector by dominated convergence using J_B, since S_N->0 there. Next let epsilon decrease to zero and k increase. This proves no finite-W mismatch on B, and countably many available screens cover that sector. At W=infinity, V>=W already gives equality. Hence full harmonic multiplicity rigidity.

## Unbounded sunflower packets: explicit automatic criterion

A packet may have one common outside congruence of modulus c_j, and individual private congruences of pairwise coprime moduli d_ji also coprime to c_j, with each full outside row their intersection. If the common center is the same for every row in that packet, independence of private coordinates gives

    beta_j = (1/c_j)(1−prod_i(1−1/d_ji)).
    
A legal activated cover chooses either the common cylinder (cost 1/c_j) or all individual rows (cost sum_i 1/(c_j d_ji)). Thus
    lambda_j(0) <= (1/c_j) min(1,sum_i 1/d_ji)
                <= beta_j/(1−exp(−1)).

No bound on the packet size or outside row reuse is required. The inequality follows from product(1−x_i)<=exp(−sum x_i) and concavity of 1−exp(−t) on [0,1], plus monotonicity beyond one. The same argument covers a finite packet of bounded-arity independent-coordinate labelled rows with a uniform mixed-face approximation, when that approximation is available; this theorem does not require bounded arity.

## Strict arithmetic example

Use shared prime set {2}. On the even core A={x=0 mod 2}, take infinitely many centers c_j, distinct fresh odd primes with sum_j 1/c_j<1/4. For every center choose a finite private group of fresh primes d_ji with sum_i 1/d_ji>=c_j. All prime sets are disjoint between packets. This is possible by partitioning the prime harmonic series into divergent reserves and a sparse center subsequence, taking finite groups successively. Put zero residues on center and petal. Each even-Haar address has **infinite raw conditional reciprocal load**, since each packet contributes at least one to it. But at most finitely many centers are hit almost surely, by Borel-Cantelli, and every packet is finite. Thus original W is finite almost surely on the even core. The probability of no center hit is at least 3/4 conditional on even, so total Haar survivor mass is at least 3/8. Outside read at the row level is unbounded (indeed each group needs a growing number of petals).

To also make the *global effective* reciprocal cost divergent, add pairwise disjoint odd dyadic hosts H_j={x=2^j−1 mod 2^(j+1)}, j>=1. On H_j put finitely many new sunflower centers from a divergent reserve with sum 1/c >=2^(j+1), and choose each finite private petal group with reciprocal sum >=1. Each host's total beta budget contributes at least 1−exp(−1) to integrated effective load, so the global integral diverges. All cores form a laminar family and all packet prime sets are disjoint. Every full modulus is distinct because each petal is fresh. The theorem applies with D=1 and omega<=1, preserving the positive even survivor. This is not a reduction to summable total effective mass. Deleting rows of summable original reciprocals cannot repair the original conditional divergence hypothesis on the entire even core, since their conditional reciprocal mass there is summable and W remains finite there.

A related useful surgery: arbitrary packets with sum_j mu(A_j) lambda_j(0)<infinity may be adjoined to any known rigid family, with no width restriction on those adjoined cores, provided the packets are finite. Their activated tail cover cost tends to zero by domination and activation-compatible fractional covering. This is the packet-scale extension of the summable-row surgery, with no restriction on the raw reciprocal sum of the added rows.

## Fresh archive lenses

- [December weighted sunflower clock layer set cover](https://github.com/eliottcassidy2000/math/blob/c0f5318f9ce055fb9f2b5cf41c1c7738babc556c/05-knowledge/results/riemann_weighted_sunflower_clock_set_cover_full_local_polytope_20261211.md) separates the paid common pair from petal-specific reports. Our independent center/petal union has exactly this two-option cover budget; the matching-polytope hardness itself is not imported.
- [July S21 real interval block engine, gap_exists](https://github.com/eliottcassidy2000/math/blob/93b2010878dc2aa65c4ea13444423a39f834b472/04-computation/lean/TournamentH7/TournamentH7/LRCBlockSix.lean) charges an actual skipped blocker to the clipped-window budget. The physical activation of a divisor-cover ancestor is the arithmetic analogue; unactivated congruence representatives would break this charge.
- [October S41 signed ROOT transport energy ledger](https://github.com/eliottcassidy2000/math/blob/80996e62fd70a7ddda58a8c9d433e88541d6815c/01-canon/theorems/THM-4667-energy-ledger-of-the-signed-root-transport-partial-currents-merge-cross-terms-and-the-octave-trace.md) keeps merge cross terms and the unrooted complement instead of counting source energies independently. Here a shared center makes raw row costs count correlated events repeatedly, so the effective packet is charged before the stopping argument. No Collatz assumption is needed.

All results above are restricted arithmetic #25 classes. They do not prove a bounded cover approximation for every possible packet or settle the unrestricted problem.
