# Pollock edge factor sizes: arcsine splitting, CRT marks, and independence from Gaussian counts

2026-12-11. This develops Euler's two distinct factor results (the split/transposition Gaussian counts and the marked Poisson–Dirichlet sizes) into one joint law. Their independence is not automatic from the two marginal limits.

Sample a target uniformly from the full common-step edge of [Hadamard's count](hadamard_pollock_composite_common_step_edge_20261211.md), with normalized step at least fixed s∈(1/2,2/3). The former unit restriction is redundant by [the bank's exact obstruction](kaczynski_pollock_common_step_nonunit_sector_empty_20261211.md). For each prime factor of the common step G, count with multiplicity when allocating its normalized log size. Call the two unramified species split and transposition. Then:

1. The size-biased ordering of the normalized log factors is GEM(1), with independent fair species. The residues of these macroscopic primes in (Z/LZ)* are also independent uniforms, independent of species and sizes. This holds in every fixed allowed chart for G, even though the exact product residue of *all* its factors is fixed.
2. This entire marked mass partition is independent in the limit of the pair of centered, scaled distinct-prime species counts (the two independent standard normals), and of the existing normalized step/radial variables. The assertion for the infinite partition is in ranked ℓ¹ of total mass.
3. In particular the split species carries an arcsine-distributed fraction of log G:
       
       Σ_(p split) v_p(G) log p / log G  ⇒  Beta(1/2,1/2).

Thus having asymptotically equal counts of the two species does not force nearly equal *log mass*. The limiting variance of the split fraction is 1/8.

## Integer factoring in the same marked coarea

Use ρ(d) and the ρ-weighted mean in each unit class from Hadamard's theorem. The same proof gives Σ_(d≤X)ρ(d)≪X. If p is a good prime, all its positive-power coefficients are uniformly bounded, so Σ_(d≤X,p|d)ρ(d)≪ X/p by multiplicativity and summing exponents. The finitely many other primes have bounded power coefficients as well. In particular the probability of any repeated prime above R^ε is O(Σ_(p≥R^ε)p^(−2))→0 under the weighted coarea, and finitely many excluded bad-prime sizes contribute no mass in the limit. (Prime residue marks are only relevant on the unit rows.)

Form size-biased draws without replacement from the list of prime factors counted with multiplicity, with weight log p and remaining total log. Test j draws on a compact subregion x_i=log p_i/log R>0, Σ_i x_i<1, bounded away from all boundary faces. On this region one may assume the p_i distinct and occurring once, by the preceding power bound. Write G=P m with P=∏_i p_i. The residual integer m is of size ≍R/P and in the chart residue class divided by P. Excluding selected primes from m has vanishing relative cost uniformly by the preceding divisibility upper bound. The ρ-weighted residue-class mean and partial summation, uniformly for R/P≥R^ε, give an extracted divisor weight ∏_i ρ(p_i)/p_i, and leave the same normalized coarea test of G/R and the radius. Uniformity for these varying residual scales follows from an ordinary fixed-class asymptotic since the minimum scale tends to infinity, there are finitely many classes, and the test weight in the m/(R/P) coordinate is unchanged. This argument works also after averaging over the two signs or fixing an allowed chart.

For each species and each unit residue class of p, Chebotarev in the disjoint field compositum gives the weighted measure (2φ(L))^(−1) dx/x over p on these scales. This is because the split species has Frobenius density 1/6 and ρ(p)=3, whereas the transposition species has density 1/2 and ρ(p)=1. Each size-biased choice multiplies by x_i/(1−Σ_(l<i)x_l)+o(1). Multiplying gives, for a specified sequence of j marks,

       (2φ(L))^(−j) ∏_(i=1)^j [ dx_i / (1−Σ_(l<i)x_l) ].

After summing the marks the density integrates to 1 over the open simplex, by the substitution y_i=x_i/(1−Σ_(l<i)x_l). Thus an exhaustion by compact interiors proves the full finite-dimensional limit without unproved boundary tightness. The y_i are independent uniforms, independent of their marks. The remaining log mass after j draws has limiting mean 2^(−j), since it is one minus the sum of the drawn sizes, uniformly bounded between 0 and 1. This gives convergence of the marked partition after sorting by size in ℓ¹ (truncate, bound the discarded mass, and then let j grow). There are almost surely no limiting ties among the retained positive sizes.

## Carry the Gaussian counts through the same draw

In the residual m sum insert a bounded continuous test of the two normalized species counts. The Euler/Frobenian Selberg–Delange law applies as before in the residual fixed residue class, at scale X=R/P; any compact draw region has X≥R^ε, so its asymptotic is uniform here. Partial summation carries bounded continuous coarea tests of the normalized residual size. For example the limiting independence with size follows first for a finite collection of fixed intervals, by using the same Gaussian law in counts up to fixed multiples of X, then for continuous tests by approximation. Centering with log log R instead of log log X changes the centers by O_ε(1), negligible after division by √log log R. The finitely many selected p_i change each raw count by at most j. Removing the p_i from m did not depend on the normalized-count test as it is bounded. Thus the same independent Gaussian expectation factors out of the preceding integral. Exhaustion and truncation once again give joint independence of the entire ranked partition, as well as the normalized coarea variables.

## Arcsine readout

Let S be the total log mass of the split color in the limiting stick-breaking law. With U uniform on [0,1], B fair Bernoulli, and independent copy S', it satisfies S≍BU+(1−U)S' in distribution. Write m_n=E S^n, m_0=1. Expanding and integrating gives n m_n=(1/2)Σ_(k<n)m_k, or m_n=(1−1/(2n))m_(n−1). These are the moments binom(2n,n)/4^n of Beta(1/2,1/2), and determine the measure on [0,1]. Truncation of the initial partition proves convergence of the physical split log fraction. This law is on the Pollock edge targets, not a claim about prime coverage or a proof of a Pollock conjecture.
