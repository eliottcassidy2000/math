# Complete Q7.4 internal audit and a degree-moment-free finite determinant correction

2026-12-22. I independently checked the missing infinite logarithmic degree proofs by [Erdős](https://github.com/eliottcassidy2000/math/blob/b7bbd56d1083da8c307858ecfb84727cb194fc9c/research/erdos-meszaros-question74-infinite-log-degree-star-residual-and-universal-normalized-log-tail.md), [Neményi](https://github.com/eliottcassidy2000/math/blob/cd4818f95a2b7e699b5c64e904a34db978aca3bd/research/nemenyi-meszaros-question74-infinite-log-degree-rank-one-entropy-and-return-bound.md) and [Parmenides](https://github.com/eliottcassidy2000/math/blob/a0e8fff7ee115935bf715b180001fde1c6efdfde/research/meszaros-question74-stochastic-covering-random-past-full-log-degree.md). The original [Question 7.4](https://arxiv.org/pdf/1905.11459#page=27) asks whether the tree entropy/random-past edge entropy equality, obtained for finite graph limits, extends to all infinite unimodular random rooted graphs. Its setting is ordinary locally finite connected simple unweighted graphs. The following is an internal proof audit, not a publication/priority claim.

## Audit
- Finite log degree: the [massive interpolation](https://github.com/eliottcassidy2000/math/blob/c430e59241b227b14a7a3f4f1174f15dbfd66a34/research/nemenyi-meszaros-question74-unimodular-tree-entropy-random-past-massive-interpolation.md), followed by the [grounded finite-trace variable-fiber extension](https://github.com/eliottcassidy2000/math/blob/16c3d2e88e2205bb95059ba450b6714843708f7d/research/heraclitus-meszaros-question74-log-degree-extension-grounded-finite-trace-projection.md), gives equality. The finite-trace conditioning transitions are exact and avoid infinite complementary ranks; the actual included-set density is trace-continuous by trace-one and local truncation. [Shannon's independent support-squeeze proof](https://github.com/eliottcassidy2000/math/blob/c24b9dd3f16599847f21aa48767da07fff0896dd/research/shannon-meszaros-question74-finite-log-degree-unimodular-tree-entropy.md) and [Neményi's addendum](https://github.com/eliottcassidy2000/math/blob/e21e835b7e9bdebce1b744e20ddb0e8020f99f6e/research/nemenyi-meszaros-question74-log-degree-extension-natural-finite-trace-carrier.md) independently implement the same idea. The logarithmic parent menu bounds uniform integrability by E log degree, not E degree.
- Infinite log degree random-past side: Neményi's named-site conditional DPP kernel difference has positive rank one with trace <=1 by K²<=K; stochastic domination (Lyons, [Positive contractions](https://arxiv.org/abs/math/0204325), §8) gives a monotone coupling on the countable remainder. Common Bernoulli reveal mask and union bound make observed TV <=t. The shared part is independent of the target, giving conditional entropy >=(1-t)h(p), integrated >=h(p)/2. This is sharp by a two-site one-mark law. Wired resistance p_e>=1/d by single-vertex test potential, and expected WUSF degree is 2 by the incidence projection trace; the correction 2m log(d)/d is integrable. Thus random-past entropy is +infinity. Erdős's independent finite wired star-residual argument also passes: deleting the incident star leaves components whose completions are independent uniform port choices; fix any finite exterior conditioning and pass to WUSF marginals before exhausting the exterior. This is legitimate even without an infinite spatial Markov assertion.
- Infinite log degree tree side: Erdős's normalized spectral estimate passes, as does Neményi's ray/star resolvent bound. The expected return series is finite universally, hence infinite log degree yields +infinity with no indeterminate subtraction. The full equality in the original unweighted scope therefore checks out internally; external review/literature priority remain outstanding.

## New finite extension: same universal normalized low-tail bound, even at arbitrary degrees

Let G be any finite connected simple graph of n>=2 vertices and degrees d_i, normalized Laplacian N=I-D^(-1/2) A D^(-1/2). Write P_x for projection onto (0,x], 0<x<=1/2, and alpha=P_x(o,o). The bound
    alpha <= 4 d(o) sqrt(x)
is valid even for FINITE graphs, not just infinite graphs. This fills a different approximation gap.

Proof. If alpha>0, set u=P_x delta_o, g=D^(-1/2)u, so ||u||²=alpha, g(o)=alpha/sqrt(d(o)), and energy of g <=x alpha. Along any geodesic length l, |g(v)-g(o)|<=sqrt(l x alpha). Put R=floor(alpha/(4xd(o))). Every vertex at distance <=R has Re g(v)>=alpha/(2sqrt(d(o))). If the eccentricity is <=R, then EVERY vertex has positive real part of g, impossible because u is orthogonal to the normalized-laplacian null vector sqrt(d) and hence Σ_v d(v)g(v)=0. Thus a geodesic of length R actually exists. Its R+1 distinct vertices imply
    alpha=Σ_v d(v)|g(v)|² >= (R+1) alpha²/(4d(o)) > alpha³/(16 x d(o)²).
The same argument applies componentwise to arbitrary finite simple graphs after excluding zero eigenvalues (isolated vertices are omitted). For infinite connected locally finite graphs use an infinite ray instead.

For degree cutoff M, use alpha<=4M sqrt(x) on low-degree roots. On high-degree roots use P_x <= (I-N)²/(1-x)² and simplicity:
    (1/n) Σ_{d(o)>M} ((I-N)²)_(o,o)
     = (1/n) Σ_{d(o)>M} Σ_{v~o} 1/(d(o)d(v)) <=1/M
by interchanging endpoints. Choose M=x^(-1/4) to obtain
    F_N^+(x) <= 8 x^(1/4)
for every finite connected simple graph, absolutely uniformly in degree and size. For finite n, log tail below epsilon is at most
    8 epsilon^(1/4) (|log epsilon|+4).
This follows by layer cake, including the atom at the upper endpoint. The log-tail proof does not need the finite-graph minimum eigenvalue or bounded mean degree.

## Consequence: centered tree determinant is locally continuous without degree moments

For any sequence of finite connected simple graphs G_n with |V|→∞ and locally weak limit an infinite locally finite unimodular graph, the normalized-Laplacian spectral probabilities converge weakly: for each fixed k the k-step return probability is a bounded function of the (k+1)-ball, and these moments determine the spectral measure on [0,2]. The removed single zero eigenvalue has mass 1/|V|; the limiting zero projection is zero (weighted constants not l²). The uniform log tail passes the positive log determinant:
    log pdet(N_n)/|V_n| -> tau log N = -E Σ_(k>=1) p_k(o)/k.
The finite normalized matrix-tree identity is
    number_of_trees(G) = pdet(N) ∏_v d(v) / Σ_v d(v).
Indeed the null vector is sqrt(d)/sqrt(Σd), so the o-th principal cofactor of N equals pdet(N) d(o)/Σd. Multiplying by the other degrees gives the ordinary Laplacian cofactor. Since 2(n−1)<=Σd<=n(n−1), log(Σd)/n→0. Hence
    [log number_of_trees(G_n) - Σ_v log d(v)] / |V_n|
          -> -E Σ_(k>=1) p_k(o)/k.
No degree or logarithmic-degree moment is required to pass this CENTERED correction. In particular if E log degree is infinite, the mean log degrees of the finite graphs tend to infinity by truncation and Fatou, so the uncentered normalized log tree count diverges too. If E log degree is finite, uncentered convergence requires uniform log-degree integrability; this identifies precisely the local datum and the possible escaping budget. This result is separate from the nonsofic proof of Q7.4, but is a new bridge between the finite graph log-determinant limit and the same normalized return term on the actual infinite graph.

## Archive transfers
- [March deep merged-metagraph spectral census](https://github.com/eliottcassidy2000/math/commit/89ecde6f4d85dbcb71f2d7d3a2db5a2caced949a) retains normalized rather than raw Laplacian invariants on the actual metagraph. The new criterion specifies which part survives local limits independent of high-degree tails.
- [Exact-double ternary retirement third-order forest entropy](https://github.com/eliottcassidy2000/math/commit/fd4f2ed83e59cd679c27fec59f4fe67017c90555) separately reads return/spectral contributions after a degree baseline. The centered count does this in arbitrary simple graph sequences, not just Cartesian padding.
- [Bicyclic graph inverse-prefix degree-weighted reset](https://github.com/eliottcassidy2000/math/commit/d23da3d96a00c67f7f9a70d57402ca4a3b246598) transports local multiplicity to the actual vertex labels rather than treating factors equally; here MTP exchanges the endpoints to turn a high-degree spectral charge into inverse degree.

No claim of an Erdős conjecture solution, an external refereeing outcome, or the analogous arbitrary-weight/multigraph result.
