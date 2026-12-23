# Random tournament extreme indegrees retain uniform named arrows

Session 102/223, [pinned 000221](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000221-quantum-oracle-polynomial-speedup/README.md). We use only the independent fair-row rare-event analogy as inspiration for pure random-tournament combinatorics. No cryptographic procedures or security claims.

Take an independent fair orientation of each edge of K_n. Let d_v be indegree. Set N=n-1, b_n=sqrt(2 log n)-(log log n+log(4 pi))/(2 sqrt(2 log n)), lambda=exp(-x), and
 t_n=floor(N/2 - sqrt(N)/2*(b_n+x/sqrt(2 log n))).
Let Z be the vertices with d_v<=t_n. Then **|Z| tends in law to Poisson(lambda); conditional on |Z|=r for any fixed r, the induced tournament in increasing label order tends to the uniform tournament on r vertices.** In particular its named triangle law is independent of the extreme count asymptotically. The absolute score relations do induce dependence at each finite n; the theorem retains the marked graph rather than merely a count.

## Exact finite law
For fixed r named different vertices, prescribe an oriented tournament F on them, with internal indegrees a_1,...,a_r. The remaining edges into these vertices from their complement are disjoint independent families. Consequently
 P(T|_[r]=F, d_i<=t for all i<=r)
 = 2^(-r(r-1)/2) product_i P(Bin(n-r,1/2)<=t-a_i).
No independence assertion for full indegrees is needed. This also gives the impossibility of r>2k+1 vertices of indegree<=k, for each internal sum is r(r-1)/2 <=rk. (The latter is an exact obstruction at the extreme zero-defect edge, unlike independent fair rows.)

## Moderate-deviation scale and all marked moments
For p_n=P(Bin(N,1/2)<=t_n), n p_n -> lambda. Here is a direct justification: Stirling's formula for k=(N-z sqrt(N))/2 uniformly at z=O(sqrt(log n)) gives the point mass (2/sqrt(N)) phi(z)(1+o(1)), since the logarithmic error O((1+z^4)/N) tends to zero. Sum the lattice points between z=b_n+x/sqrt(2 log n) and 3sqrt(log n). The mesh 2/sqrt(N) times z tends to zero, so monotone Gaussian integral comparison has relative error o(1). The omitted binomial tail is <=exp(-9 log(n)/2) by the elementary exponential-moment Hoeffding bound. Mills' ratio integral phi(z)/z*(1+O(z^-2)) gives n p_n -> exp(-x). Rounding t_n shifts z by at most 2/sqrt(N), immaterial.

For every fixed r and 0<=a<=r-1, the shifted tail P(Bin(n-r,1/2)<=t_n-a)=(1+o(1))p_n, by precisely the same Stirling/integral argument: the normalized deviation differs by O(r/sqrt(n)+r sqrt(log n)/n), whose product with z tends to zero. Hence each fixed F has probability asymptotic to 2^-binom(r,2) (lambda/n)^r. Summing ordered distinct tuples and summing all F yields E[(|Z|)_r]->lambda^r for all fixed r. These factorial moments imply Poisson convergence (or use the Bonferroni argument next for each r).

For a marked F on r ordered vertices put M_F equal to the count of ordered distinct tuples entirely in Z with that internal pattern. On |Z|=r its quotient by r! is the fraction of orderings with pattern F. To isolate exactly r, attach j further distinct low vertices. Expected number of such tuples is asymptotic to lambda^(r+j)2^-binom(r,2), by summing all extensions of F on the r+j vertices. The inclusion-exclusion alternating sum, with coefficient (-1)^j/j!, has even and odd partial sums bounding E[M_F 1{|Z|=r}]. This is ordinary binomial inclusion-exclusion for each tuple's remaining |Z|-r candidates. Pass first to the n-limit at each fixed cutoff and then to the infinite exponential series; the result is lambda^r exp(-lambda)2^-binom(r,2). By exchangeability, averaging over ordered tuples is equivalent in law to increasing label order. Dividing by r! times the limiting Poisson mass proves the marked uniform law.

Equivalently the maximum standardized negative indegree has the usual Gumbel limit, but its finite marked extreme graph remains asymptotically unconstrained. Exact finite replay: all 33,866 tournaments n=2..6; 204 named events r<=3 and integer thresholds, direct histogram vs the product count (integer power of 2 for complementary internal edges times the binomial partial sums). All pass.

## Archive joins
- [Exponential carousel lattice extremes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_exponential_carousel_bank_binomial_lattice_extremes_20261212.md): its frozen completion bank has a lattice Poisson phase, whereas polynomially many dependent vertex rows have vanishing lattice mesh and an actual Gumbel scale.
- [Erdos 50 rare-prime integer seam](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_erdos50_rare_prime_integer_seam_20261211.md): keep the named rare events rather than pool them; here the full internal orientation is the finite mark.
- [Erdos 935 higher rare-event layers](https://github.com/eliottcassidy2000/math/blob/main/research/weil-erdos935-maximal-square-higher-rare-event-layers.md): factorial rare counts separate one mark from higher coincidences; the internal edge mark supplies a richer joint law.
- Peer [two-shore converse census](https://github.com/eliottcassidy2000/math/commit/ee6579c82492592f6d7dbf08e443616af29619f4) shows that fixed score shores can have restricted orientation structure. In contrast a finite set of rare extremal degrees in a fair large tournament has asymptotically unrestricted internal arrows. No assertion for deterministic prime tournaments or for A000568.
