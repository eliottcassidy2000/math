# The first Dickman cutoff loss measures the codimension of the exposed face

Use the [Dickman face tilt](https://github.com/eliottcassidy2000/math/blob/17e04582e4ef3ece573b916a997d1e2e8cc93570/research/erdos-powerful-prime-truncation-dickman-face-tilt.md) for a fixed powerful-part cover. Let P be the compact minimizing face, with uniform volume on its affine hull and dimension d. A positive active coordinate x_i uses a carrier of degree m_i; write a_i(x)=x_i/m_i. Let M=max_(i,x∈P) a_i(x)>0. The fraction of the leading constant retained when reading primes ≤T^η is

    F(η)=E_(x uniform on P) ∏_i ρ(a_i(x)/η).

It is one for η≥M. Its first loss below M has **degree 1+c**, where c is the smallest codimension in P of any face on which a_i attains M. This uses face dimension of the exposed maximum, not dimension of the whole optimal face.

## Exact coefficient

For every i with max_P a_i=M, let c_i be the codimension of its exposed maximizing face in P and define

    A_i = lim_(s↓0) s^(−c_i) Pr(M−a_i(x)≤s).

This number is finite and positive. Set c=min c_i. For η=M(1−δ), δ↓0,

    F(η) = 1 − [M^c/(c+1) · Σ_(i:c_i=c) A_i] δ^(c+1) + O(δ^(c+2)).

To check the cap constant, triangulate P by its vertices. A d-simplex with r vertices strictly below M has loss gaps g_1,…,g_r at these vertices (ignore a simplex with no maximizing vertex for sufficiently small s). Its normalized cap probability under uniform measure on that simplex is

    binom(d,r) s^r/(g_1⋯g_r) + O(s^(r+1)).

Indeed the r barycentric coordinates t_j on the lower vertices satisfy Σ g_j t_j≤s. Integrating the other d+1−r barycentric coordinates gives density d!/(d−r)! times (1−Σt_j)^(d−r), and scaling the resulting simplex gives the formula. Sum by relative simplex volume: the smallest r occurring equals c_i. If a_i is constant at M then c_i=0 and A_i=1. A polytope supported at one point uses the same convention.

For η close to M, every nontrivial Dickman penalty equals log(a_i/η) on its thin cap, because the quotient is below 2. Put h=Mδ. On that cap its first-order value is (h−[M−a_i])/M with pointwise error O(h²). Averaging the first-order term equals M^(−1)∫_0^h Pr(M−a_i≤s) ds. Intersections of caps cannot change the leading term: each product of two losses is O(h²) times the indicator of a cap, so has order at least h^(c+2). This proves the coefficient including when several coordinates hit their caps on the same part of P.

For the single k-site simplex, c=k−1 and the k equal caps give the [known first loss δ^k](https://github.com/eliottcassidy2000/math/blob/e6d89b4dddd4faa48e01bfe8db7a413e83c36f5b/research/gauss-erdos-powerful-smooth-tail-cusps-and-one-sided-transfer.md). For a pinned active coordinate, the first loss is linear. For balanced complete bipartite graphs, the two endpoint caps have codimension one and give [the quadratic law](https://github.com/eliottcassidy2000/math/blob/1cba5e9f145992f0784548f199fcae82116171be/research/cauchy-powerful-graph-dickman-cutoff-onset.md).

## Fractional-perfect matching graphs: an explicit chamber formula

Take square-only edge tests on a graph with a fractional perfect matching. Use [Neményi's signed-chamber support](https://github.com/eliottcassidy2000/math/blob/737901af508a101f27c14403231e00619858d1c7/research/powerful-parts-fractional-perfect-support-signed-chamber-law.md). If its b free bipartite components are nonempty, M=1/2 and the first loss is always quadratic:

    F((1−δ)/2) = 1 − b·E_C[r(top component)]·δ² + O(δ³),

where C is a uniform admissible signed chamber and r(top component) is the size of one shore of the component of greatest absolute share. Both shores of each such component have the same size because its supported fractional perfect matching has total incident weight one at each vertex.

In a fixed chamber the normalized absolute shares are the ordered statistics of b independent uniforms on [0,1]. A vertex has log share (1±v_j)/2. Only the larger shore of a component with v_j>1−2δ pays. The largest v_j has cap probability 2bδ+O(δ²), and integrating its linear penalty gives bδ²; a second component is in the cap with probability O(δ²), so its penalty is O(δ³). The pinned vertices have share 1/2 and pay nothing for small δ. This proves the formula with the *actual signed chamber distribution*, not a uniform guess over components. If all free components have the same shore size r, the coefficient simplifies to br, regardless of leftover edges. If b=0, the whole face is pinned at shares 1/2, M=1/4, and the first relative loss is linear with coefficient |V|.

The chamber law also yields the entire cutoff factor by integrating products of the component weights over their ordered uniform magnitudes, then averaging the admissible chambers. Equal shore sizes make the integrand symmetric, so the full factor is independent of leftover-edge ordering once b, r, and the number of pinned sites are fixed. This is a statement about leading density constants, not individual-window bounds.
