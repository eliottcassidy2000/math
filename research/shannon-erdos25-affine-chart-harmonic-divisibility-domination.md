# Erdős #25: locally summable affine-chart rigidity by harmonic divisibility domination

This is an arithmetic restricted theorem, extending the [infinite rigid host-tree principle](https://github.com/eliottcassidy2000/math/blob/7f51b68525ecb4e6e9ff8b551f52bb3b84c3fb63/research/euler-erdos25-infinite-host-tree-rigidity.md) in a different direction: a whole affine chart can be one certified module, even if its internal moduli have no useful laminar arrangement. The [original #25 statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean) remains open.

## 1. A sharp finite harmonic domination lemma for arbitrary sets of multiples

For any union U of sets of positive multiples, let mu(U) be its profinite Haar measure and h_X its normalized harmonic measure on [1,X]. Then for EVERY X,

    h_X(U) <= mu(U).

Indeed for primes p<=X take independent geometric valuations v_p with Pr(v_p=k)=(1-1/p)p^(-k). Their product T=prod p^v_p conditioned on T<=X has exactly probabilities 1/(n H_X) for 1<=n<=X. Membership in a set of multiples is increasing in every valuation, while T<=X is decreasing. Opposite monotonicity on a product law gives nonpositive covariance: in one variable this follows from the independently sampled pair formula for covariance, and induction over variables proves it for the finite product. Discard generators >X and ones using primes >X (they do not divide n<=X); restoring them can only increase Haar measure. This proves the inequality, with best universal coefficient 1 (U all integers). Finite union periodicity and monotone lower approximation then prove the log-density statement for arbitrary multiples sets. In particular for finite-prefix approximants U_K increasing to U, h_X(U minus U_K) tends to mu(U)-mu(U_K); this quantitative-in-prefix statement also works after restriction to a fixed arithmetic progression, by domination of the restricted tail by the unrestricted one.

## 2. Affine chart theorem

Partition the distinct moduli into countably many charts J_j. On chart j choose reduced rational constants c_j/d_j with integers d_j>=1, gcd(c_j,d_j)=1, such that each n_i in that chart is coprime to d_j and its residue is

    d_j a_i = c_j (mod n_i).

Assume |c_j|<d_j n_i and d_j<=n_i^kappa for one fixed kappa>=0. Let U_j be the union of the chart's full residue cylinders, W the full Haar hit count and V the activated integer hit count. Suppose up to a Haar-null set the finite-W points are covered by periodic screens B on each of which

    sum_j d_j mu(B intersect U_j) < infinity.

Then V=W in every harmonic joint limit. In particular the logarithmic density in #25 exists with value mu(W=0).

For integer-shift charts d_j=1 this condition says simply that the number of occupied distinct affine charts is locally integrable on the finite-multiplicity sector. A chart may itself contain infinitely many true hits, with divergent reciprocal sum, and all actual residues within that chart need not equal a single fixed representative. The weighting by d_j is sufficient, not claimed necessary.

### Fixed chart rigidity

For a fixed chart j let t=d_j n-c_j. Apart from finitely many early integers t>0; raw (unactivated) count equals the number of chart moduli dividing t. For each k the raw count >=k is a union of multiples of lcms of k distinct chart moduli. By Section 1 its finite-prefix tail has harmonic mass tending to zero on t<=Y as the prefix grows. Restricting t to t=-c_j mod d_j and replacing harmonic t-weights by n-weights changes the tail bound by at most a constant depending on the fixed d_j,c_j (away from finitely many initial integers). The finite-prefix tests themselves are periodic in n. Thus each raw count jointly converges with the Haar address to that chart's Haar count W_j, including the infinite value. Since activated V_j is bounded by raw count and eventually dominates every fixed finite prefix, the same is true of V_j. This argument is not an induction requiring a finite number of rows.

### Uniform activated domination of chart unions on any periodic screen

Let B be one residue b mod M initially. A chart hit at n<=X has n>=n_i and therefore 0<t=d_j n-c_j<2d_j n, with d_j<=X^kappa. Put g=gcd(d_j b-c_j,d_j M). Then t=g u where u belongs to a fixed reduced residue modulo d_j M/g. A row n_i divides t iff m_i=n_i/gcd(n_i,g) divides u. Rows with gcd(m_i,d_j M/g)>1 cannot hit. Let U' be the union of multiples of the remaining m_i. Since the remaining m_i are coprime to the reduced progression modulus, their profinite joint law along that progression is unrestricted. Equivalently, conditioning the original address on n=b mod M gives

    mu(B intersect U_j) = mu(U')/M.

For the actual harmonic read we may drop the reduced progression restriction and apply Section 1. Using 1/n<2d_j/t gives

    h_X(B intersect activated U_j)
        <= (2 d_j/g) (H_floor(2d_j X/g)/H_X) mu(U')
        <= 2 M (kappa+4) d_j mu(B intersect U_j),   X>=2.

The last harmonic ratio uses d_j<=X^kappa when some row is activated, and H_X>=log X; if no row is activated the left side is zero. Sum over the disjoint residue classes forming B. This is a uniform screen bound for the ENTIRE union of a chart, independent of its raw reciprocal sum, its largest modulus, or its internal overlap graph.

### Tail chart exhaustion

Take any harmonic joint limit of the address, full count and all chart counts. Fixed chart rigidity gives V_j=W_j simultaneously. For a periodic B from the hypothesis, the union bound and preceding domination give

    limsup_X h_X(B intersect union_{j>J} activated U_j)
        <= 2M(kappa+4) sum_{j>J} d_j mu(B intersect U_j) -> 0.

If V>W at a finite-W address in B, either some fixed chart count differs (impossible) or the full count exceeds every finite sum of chart counts. For each fixed J the latter requires an active tail hit, by the clopen finite-prefix count comparison on the compactified count space. The displayed tail bound kills this event. Cover the finite-W sector by the countable collection of periodic screens and use finite-prefix domination at W=infinity. This proves the theorem.

## 3. Literal example with unbounded rational denominators, raw divergence, and positive survivor

Take d_j=2^j,c_j=1, j>=1. Choose distinct odd anchor primes p_j>2^(3j+5) and pairwise disjoint private prime sets Q_j, disjoint also from all anchors, with sum_{q in Q_j}1/q=infinity for every j. Such choices follow by interleaving finite blocks from the divergent prime reciprocal sum, always avoiding finitely many previously assigned primes; anchor selection can likewise be interleaved. Put n_i=p_j q for q in Q_j, assigning the unique inverse of d_j modulo n_i. All moduli are distinct; d_j<n_i; raw sum diverges on each chart. No fixed integer shift can describe an entire j-chart because d_j s-1 cannot be divisible by arbitrarily large distinct n_i. Yet U_j is contained in the cylinder d_j n=1 mod p_j, so mu(U_j)<=1/p_j. In particular sum_j d_j mu(U_j)<1/16 and survivor Haar mass >=1-sum_j 1/p_j>0. The theorem proves the actual activated log density and full count rigidity, not merely a conditional distribution.

One can equally use charts with no single common anchor, as the proof depends only on the entire shifted/affine multiples union measure, not on a covering decomposition into divisor cylinders. This is complementary to summable host surgery and stopped ancestral loads.

## Three archive routes

- [Exact fourteen-shift 24-cell affine chart minimum](https://github.com/eliottcassidy2000/math/commit/b2cfa399487f8497cbb67afad571c4b2d043ff0c) suggests retaining the chart's marked affine equation rather than sorting all congruences by modulus alone.
- [Ordinary shifts giving finite Collatz edits at arbitrary affine slopes](https://github.com/eliottcassidy2000/math/commit/2836fbd97ad1886df606383fea7d75141b3bad94) suggests that an affine coordinate can carry a collection of otherwise distinct modular tests; here the exact activated positivity bound controls its use.
- [Rank-sensitive Haar coalescence clocks](https://github.com/eliottcassidy2000/math/commit/8de8989efbf98028a27b699237ed16d14c) suggests separating the true integer read from independent profinite coordinates; the conditioning on product<=X is the exact coupling in this theorem.

The remaining barrier is a family whose rows cannot be captured by rigid affine (or other) charts with summable local union charges, or where full finite multiplicity still lies outside such screens. No unconditional #25 solution claimed.
