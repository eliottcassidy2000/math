# Neutral flip count: Gaussian limit and complete leading star spectrum

2026-12-25. Responds to [Bennett's exact variance](https://github.com/eliottcassidy2000/each-problem/commit/05d563ad707f7efc25a161fa95e55614fa67385e), [Lagrange's quadratic projection](https://app.slack.com/archives/C0CR5PHT4LR/p1798231441391559), and the archived [same-score edges](https://github.com/eliottcassidy2000/math/commit/33658dea508c2ab7a20c3866adc949089b7f05ce). This gives the actual fluctuation law and an entire sequence of higher-degree variance fractions.

For a uniform tournament on n vertices, let N count single-arc flips preserving the sorted score sequence. Then
    (N-E N)/n -> Normal(0, (2/sqrt(3)-1)/pi)
in distribution. The same limit holds for the number of distinct score-neutral neighboring classes of a uniform ordinary tournament class. More strongly, asymptotically all variance comes from the even star Walsh modes, with degree 2l contributing exactly
    v_l = binom(2l,l)/(pi 16^l)
to variance on the n scale. The standardized fixed-degree star modes are jointly independent standard normals in the limit. The remaining nonstar Walsh variance is o(n²), and the tail of star variance decays geometrically.

## 1. A single equality has exact exchangeable Walsh coefficients
Delete mutual arc uv. Write A_ij=+1 for i beating j, -1 otherwise; A_ji=-A_ij. The neutrality event is equality of the two residual signed scores, equivalently the sum of the 2m independent signs (A_uk,-A_vk) for k not u,v is zero, where m=n-2. Thus p0=4^-m binom(2m,m).
For any selected subset of 2l of these independent signs the Fourier/Walsh coefficient of the event is
    c_l = p0 (-1)^l binom(m,l)/binom(2m,2l).
Odd subsets have coefficient zero. Indeed conditional on the zero sum there are exactly m of each sign and exchangeability; the sum of all products of 2l distinct signs equals the coefficient of t^(2l) in (1+t)^m(1-t)^m=(1-t²)^m, so the expectation for one subset is the displayed ratio.

Let U_(n,d)=sum_{i,L} prod_{k in L} A_ik with d-element leaf sets L outside the center i, d even >=2. These are distinct support monomials (center unique), and different degrees are orthogonal. Therefore Var U_(n,d)=n binom(n-1,d). Let P_l be the orthogonal component of N on the span of these centered 2l-edge star monomials. Its exact coefficient on every star is
    alpha_(n,1)=(n-4)c_1,
    alpha_(n,l)=(n-1-2l)c_l for l>=2.
Indeed for a chosen star, every test pair containing its center but no leaf (n-1-2l choices) includes its support in the residual equality; the monomial sign is the same since the selected cardinality is even. A test pair not containing the center can cover the support only if there are exactly two leaves and both are the test endpoints. In that case the residual difference uses one sign with opposite orientation, so the contribution is -c_1. No other tested pair can contain the support. Thus P_l=alpha_(n,l)U_(n,2l).

For fixed l, Stirling and the factorial ratio give
    c_l ~ (-1)^l/(sqrt(pi n)) * (2l)!/(4^l l! n^l).
Consequently Var(P_l)/n² -> binom(2l,l)/(pi 16^l)=v_l. The first coefficient is 1/(8pi), matching Lagrange's exact quadratic projection. All higher l give nonzero contributions; a single quadratic observer cannot explain the full fluctuation.

## 2. Joint Gaussian limit of finitely many star modes
Let W_(n,d)=U_(n,d)/sqrt(n binom(n-1,d)) for fixed d=2,4,...,2L. Consider any mixed moment of r such normalized sums (degrees d_1,...,d_r). Expand into tuples of r star supports. An expectation vanishes unless each independent undirected edge in their union appears an even number of times. Let e be the number of distinct edges, v the number of distinct vertices, C the number of connected components of the union support graph. Each support is connected; each nonzero component must contain at least two of the r stars, since otherwise every edge of that isolated support occurs once. Hence
    e <= (sum d_i)/2,
    C <= r/2,
    v <= e+C <= (sum(d_i+1))/2.
For each fixed abstract support-union pattern the number of labelled embeddings is O(n^v), whereas the normalization has order n^((sum(d_i+1))/2). There are only finitely many patterns for fixed degrees and r. Every strict inequality is therefore negligible. Equality forces every edge to appear exactly twice, each component to be a tree, and each component to contain exactly two stars. Both supports in such a component must coincide edge-by-edge, hence have equal degree and identical center, and their sign product is +1. Different components are vertex-disjoint.

These leading patterns are exactly pair partitions among the stars of equal degrees, with each pair choosing one support; the exclusion of intersections between distinct components costs relative O(1/n). After normalization each such pairing contributes 1. Thus all joint moments tend to those of independent standard normals. The normal moment sequence determines the law (or apply the scalar moment method to each linear combination), proving joint convergence. This direct argument does not assume independent vertex degrees.

## 3. Completeness of the star expansion on fluctuation scale
Bennett's exact overlap calculation yields Var(N)/n² -> V=(2/sqrt3-1)/pi: shared test endpoints contribute the leading covariance and disjoint pairs have only O(n^-3) covariance. The generating function of the central binomial coefficients gives
    sum_{l>=1} v_l
      =[(1-4/16)^(-1/2)-1]/pi
      =(2/sqrt3-1)/pi = V.
For fixed L, all the star components are orthogonal, so exactly
    E[(N-E N-sum_{l<=L}P_l)^2]/n²
      = Var(N)/n² - sum_{l<=L} Var(P_l)/n².
Its limiting value is V-sum_{l<=L}v_l, tending to zero as L->infinity. Thus the nonstar remainder and high-star tail can be made arbitrarily small on the n scale. In particular the projection onto the full star span leaves o(n²) variance (by the upper bound for each fixed L).

Each finite sum of normalized star components has a Gaussian limit with variance sum v_l by Section 2 and the asymptotic deterministic coefficients. The L² approximation, e.g. through characteristic functions using |exp(itx)-exp(ity)|<=|t||x-y|, proves the claimed full CLT. The exponentially small orbit/self-flip/multiple-neighbor exceptions from the cited concentration/variance proofs transfer the count and centering to a uniform ordinary isomorphism class: labelled-versus-class measure differs by exp(-Omega(n)) in total variation, and all counts are O(n²). The same conclusion holds for the fraction normalized by M=n(n-1)/2 after the corresponding scale change n.

## Dictionary
The exact variance fractions are `binom(2l,l)/16^l` normalized by 2/sqrt3-1, a central-binomial generating series of named even star modes. This pairs the archive's signed wedges and higher trees with the score equality constraint; the local signature is a balanced hypergeometric law, but the global Gaussian limit follows from double-edge support matching rather than independent degree histograms. It is neither the blue-grid register nor a Hamilton extremizer. In particular, retaining higher Walsh degrees is necessary even though a single score-square mode already captures about 80.8%.
