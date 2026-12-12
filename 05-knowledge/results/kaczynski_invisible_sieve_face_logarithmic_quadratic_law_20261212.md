# The actual pair–cubic face has a logarithmic quadratic boundary law

2026-12-12. Works at a fixed late cutoff P, not the rescaling limit in [Gauss's joint prime-budget body](https://github.com/eliottcassidy2000/math/commit/7f005983391b3a4ac4e08b3a8d377df02e271960); it complements the [single-prime exposed hole](kaczynski_gilbreath_nonconvex_sieve_face_corrected_20261212.md). Everything is in the closure of relative singular-series weights of invisible banks, not a prime occurrence statement.

Use three marks and three far points, with primes <=P neutral. Let b_p>0 and c_p>0 be the full-hit pair and cubic Walsh magnitudes (as before), so b_p=(1+O(1/p))/(4p²) and c_p=(1+O(1/p))/(4p³). Put K=sum_(p>P)(b_p+c_p). The support face Q_12+C_123=K is **exactly** described by

    X = Q_13 = sum_(p>P) b_p ε_p,
    Y = C_123 = sum_(p>P) c_p |ε_p|,
    Q_12 = K−Y,   Q_23 = −X,   ε_p∈{−1,0,1}.

To attain K every prime must maximize Q_12+C. A partial hit must place its maximal pair b_p+c_p on 12, giving ε=0. A full hit must give positive cubic and positive Q_12=b_p, and the other pair coefficients are then opposite with magnitude b_p, giving ε=±1. These are all maximizing outcomes and all can be chosen independently in the prime-sum closure. Thus the problem is a genuine signed atomic moment set, not its convex hull.

Let F(x) be the minimum attainable Y on this face with X=x. It is even, and for all sufficiently small |x| the fiber is nonempty. For x>0 tending to zero,

    F(x) = 2x² [ log(1/x) − log log(1/x) − log 4 + 3/2 + o(1) ].

In particular the finite-prime holes do not invalidate a sharp two-term local law of the actual feasible set.

## Exact knapsack sandwich, without relaxing the upper construction

The ratios b_p/c_p are eventually strictly increasing, by their convergent expansion p+constant+O(1/p); enlarge P if needed. Choose the threshold prime q so that

    B_q := sum_(p>q) b_p <= x <= B_q+b_q.

For the lower bound put δ=c_q/b_q. Every assignment obeys δ X−Y<=sum_(p>q)(δ b_p−c_p), because a negative sign never improves this functional. Hence F(x)>=C_q+δ(x−B_q), where C_q=sum_(p>q)c_p. This is exactly the fractional threshold interpolation. For the matching **integer** upper bound keep q, then use only plus signs among primes >q to represent x−b_q. This is possible for small x: that residual lies in [0,B_q] since b_q=o(B_q), and the b_p tails have the complete-subset-sum property b_p<=sum_(l>p)b_l after a fixed cutoff. The latter follows from the prime number theorem; the usual greedy successive intervals give an exact representation in closure. Its cost is at most C_q+c_q. Thus |F(x)−C_q|<=c_q. All earlier atoms may be neutral; no fractional choice was used for attainability.

## Arithmetic expansion

The classical prime number theorem with its standard de la Vallée Poussin remainder, followed by partial summation (or two integrations by parts in the density 1/log u), yields, for L=log q,

    B_q = (4qL)^(-1) [1−1/L+O(L^(-2))],
    C_q = (8q²L)^(-1) [1−1/(2L)+O(L^(-2))].

The O(1/p) relative corrections in the individual b_p,c_p are smaller than these terms. Since x=B_q+O(q^(-2)) and F(x)=C_q+O(q^(-3)), division gives F(x)/x²=2L+3+O(1/L)+o(1). Substituting L=log(1/x)−log log(1/x)−log 4+o(1) proves the formula. In fact the nonconvex rounding bill above fractional allocation is at most c_q=O(x³(log(1/x))³), much smaller than the displayed correction.

So at this dyadic-looking two-rail seam, the hidden cubic cost does not scale as a bare square: the density of prime atoms forces the logarithm, and the actual physical choice differs from its convex relaxation only at the last prime's scale.
