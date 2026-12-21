# Every globally sparsest signed slab gauge is a coordinate gauge

2026-12-21, follow-up to [Shannon's twelve regular Petersen gauges](https://github.com/eliottcassidy2000/math/commit/a04a0bdd8c8f0fe560151437249d77bbb8bb6a0f) and [the strict triangle correlation](https://github.com/eliottcassidy2000/math/commit/40f9a454bff65dbbe8451a32f62b8a669346f8eb). All odd k≥3. This classifies the sparsest gauges, not every regular gauge at other eigenvalues.

Put k=2m+1, N=binom(2k,k)/2, D=binom(2m,m)^2. Fix representatives of the N complementary k-set pairs and use their Seidel sign matrix S with zero diagonal and S_xy=sign(2|X∩Y|−k). A gauge d∈{±1}^N yields negative-edge count
 E_-(d)=[N(N−1)−d^t S d]/4.
We prove the exact top eigenvalue D−1 of S, whose entire eigenspace is the (2k−1)-dimensional coordinate register. Consequently
 min E_-=N(N−D)/4,
 and the only minimizing projective signs are the 2k original hidden-coordinate gauges. At k=3 this gives the six cubic gauges and 15 edges, as in Shannon. At k=5 there are exactly ten minimizing gauges, each with 2,835 negative edges and regular degree 45. At k=7 there are fourteen, each degree (1716−400)/2=658. No complete enumeration of 2^N possible switches is needed.

## Named derivative intertwiner

It is convenient to work on all k-subsets with antisymmetric functions f(X^c)=−f(X). Define H f(X)=Σ_(|Y|=k) sign(2|X∩Y|−k) f(Y), including the diagonal. Under the signed restriction to opposition representatives, H=2(S+I); the even functions are killed by H.

For distinct labels a,b let U,V range over (k−1)=2m subsets of the remaining 4m labels. Write g_ab(U)=f(a+U)−f(b+U). Pair every Y containing exactly one of a,b with its transposed partner. Terms containing both or neither cancel in the difference of H at a+U and b+U. A sign difference arises exactly if |U∩V|=m, with coefficient 2. Therefore
 ∇_(ab) H = 2 M ∇_(ab),
 where M is the ordinary unsigned adjacency of the exact-intersection-m graph on 2m-subsets of 4m labels. It is D-regular, connected, and nonbipartite. Connectivity follows because any two Johnson neighbors U,U' have a common M-neighbor formed by m elements of their intersection and m outside their union, so the connected Johnson graph lies in the two-step relation. A triangle is obtained from four disjoint m-blocks A,B,C,D' using A∪B,A∪C,A∪D'.

If Hf=λf with odd nonzero f, some g_ab is nonzero (all derivatives zero would make f constant). Hence |λ|≤2D. The negative endpoint −2D is impossible by connectivity and the triangle; at +2D every derivative is constant over U, by the maximum principle on M. Write that constant c_ab. The three-label cycle identity c_ab+c_bc=c_ac follows by evaluating all three differences at the same U omitting a,b,c (such U exists). Thus c_ab=w_a−w_b for some w_i. Subtract Σ_(i∈X)w_i; all exchange derivatives vanish, giving a constant, fixed by antisymmetry. This proves f is exactly a centered additive function on the labels. Conversely H maps the additive subspace to itself and the derivative identity gives λ=2D on it (the difference of Hf and 2Df is constant and odd, hence zero). So the top S eigenspace is precisely the claimed space.

## Boolean equality and gauges

An additive projectively signed vector f(X)∈{±1}, odd under complement, has w_a−w_b∈{−2,0,2} for each pair (evaluate one legal swap). The w_i therefore have exactly two levels separated by 2, unless all equal, which would give the zero odd function. If h of the 2k labels are at the upper level, |X∩high| ranges through an interval of length min(h,2k−h,k). In order to have only two possible f-values, that length must be one. Thus h=1 or 2k−1, giving exactly ± the coordinate-mark function g_i(X)=(2·1_(i∈X)−1). Rayleigh's inequality and these exact equality cases give the stated global minimum.

The 2k signed coordinate representatives form a centered regular simplex: squared norm N, pair inner product −N/(2k−1). This follows by counting coordinate agreements on all balanced subsets. Their frame operator is (2k N/(2k−1)) times the orthogonal projector onto the top eigenspace. At k=3 the opposite extremum S=−3 from Shannon is smaller in absolute value for H (−4 versus +8), and his orthogonal frame concerns that lower S eigenspace. The previous triangle-majority cutoff and this optimization are separate statements: at k≥5 a reversal cannot preserve triangle signs, and now no arbitrary gauge can beat the coordinate gauge.

## Transfer

The full Hamming register is enormous, but the *named exchange derivative* reduces the spectral extremal problem to one positive local graph. This is the exact type of reading reduction needed in the prime/Gilbreath program: one needs a coherent derivative under actual allowed changes, rather than assuming independent local choices. No prime-gap bound follows automatically. The [marked split-line Ferrers cube](https://github.com/eliottcassidy2000/math/commit/7760b5b795ff60d6657f6b7aaf068307ef8d6c2e) preserves each named change; the [Neményi marked Hurwitz chart](https://github.com/eliottcassidy2000/math/commit/438bdd3815b39b8e291d43bc55f5a4da7af67fe4) distinguishes an endpoint from its local transport; the [integer pentagon gap](https://github.com/eliottcassidy2000/math/commit/83e8b154fb13002161b0df63e6acccb827ca67cd) similarly extracts exact rigidity by propagating equality through all local positions. This note extends the same earlier archive draws from this session rather than counting them as fresh instances.
