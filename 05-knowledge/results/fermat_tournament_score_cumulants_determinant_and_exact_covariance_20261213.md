# Exact random-tournament score moments from a square-free determinant

For a uniformly random labelled tournament, give each unordered arc one independent Rademacher sign, with opposite signs at its two ends. Write X_i=2d_i−(n−1) for the unnormalized signed score, m=n−1, W=Σ|X_i|/4, B=ΣX_i²/8 (the cycle-triangle deficit from n(n²−1)/24), and Z=Σsgn(X_i), with sgn(0)=0. This gives finite complements to the [balancing CLT](https://github.com/eliottcassidy2000/math/blob/aea5e51c241f0eb72083de8e93541c619f6fcbd9/research/random_tournament_balancing_distance_gaussian_fluctuations_20261213.md), the joint score law, and the [Eulerian expansion](https://github.com/eliottcassidy2000/math/blob/2287ff2fad77f22d93aae05772dc7139f307548e/research/random_tournament_even_read_eulerian_moment_expansion_20261213.md). In particular the determinant below is an identity for distinct marked vertices, not for repeated copies in a usual moment generating function.

## Determinant identity and the cycle correction

Choose k distinct marked vertices. Work in the commutative rational ring in formal t₁,…,t_k with t_i²=0. Let T be diagonal with entries t_i, A=J−I on these k vertices, and S=Σ t_i. Then the exact identity is
    E Π_i [1+t_i(X_i²−m)]
      = det(I+2TA)^(−1/2) exp(−tr((2TA)²)/4)
      = exp(S−S²) / sqrt(1+2S).

To see the surviving graphs, X_i²−m=2Σ_(j<l) ε_ij ε_il, with j,l different from i. An edge can survive expectation only if selected at both endpoints, so every selected vertex lies in a simple undirected cycle of length at least three. Each edge contributes a minus sign because its two ends use opposite signs. Thus the signed object is a set of vertex-disjoint cycles, each ℓ-cycle of weight (−2)^ℓ times its vertex monomial.

For M=2TA the logarithm of det(I+M)^(-1/2) is Σ_(ℓ≥1) (−1)^ℓ tr(M^ℓ)/(2ℓ). Nilpotence kills repeated vertices; ℓ≥3 folds the two directions and ℓ possible starting sites to one copy of each simple cycle. The trace at ℓ=1 vanishes, but ℓ=2 falsely traverses one edge twice, so subtract precisely tr(M²)/4. The matrix determinant lemma gives det(I+2TA)=(Π_i(1−2t_i))(1+2S), and tr(M²)=4S². This proves the formula. In particular the joint cumulant of r≥3 distinct squared scores is (−2)^r (r−1)!/2 (Euler's cycle law), and their centered joint moment is r! [z^r] exp(z−z²)/sqrt(1+2z). This series is not the moment generating function of an ordinary real random variable: its variance coefficient vanishes but its cubic term does not.

More generally, for functions f_i of the marked score, let a_j(f_i) be the one-vertex Walsh coefficient of any size-j subset of its m incident signs. The mixed moment equals the sum over simple graphs G on the marked vertices of (−1)^|E(G)| Π_i a_(deg_G(i))(f_i). The same edge cancellation proves it. For even reads only even degrees survive; for odd reads only odd degrees survive at those vertices. Joint cumulants retain the connected graphs: summing partition Möbius coefficients over partitions coarser than a graph's component partition gives zero unless connected. As an example, for one arbitrary even f at a marked hub and r other squared scores, connected graphs are bouquets of cycles meeting only at that hub. The exact cumulant is
    (−1)^r 2^r r! [z^r] Σ_(j≥1) [(-1)^j a_(2j)(f)/j!] (z²/[2(1−z)])^j.
After removing the hub, j undirected path components each have at least two labelled vertices. The labelled path on ℓ≥2 vertices has ℓ!/2 arrangements; adding the hub uses r+j total edges, which gives the displayed weight.

## Exact finite covariance and parity

Let μ=E|X_i| and η=1 when m is odd and zero otherwise. Because the two conditional laws of |X_i| given its shared arc with X_j are equal, |X_i| and |X_j| are **exactly independent** for i≠j (and so are any even reads at different vertices in pairs). The graph expansion shows why this is not independence of triples.

Discrete integration by parts gives E|X_i|³=(2m−η)μ. In detail, with Y the sum of m−1 signs, E Xg(X)=m E[g(Y+1)−g(Y−1)]/2. For g(x)=x|x| the right side is m(2E|Y|+P(Y=0)); E|X|=E|Y|+P(Y=0). If m is odd, μ=mP(Y=0) by taking g=sgn; if m is even P(Y=0)=0. These identities yield
    Var(W) = n(m−μ²)/16,
    Var(B) = nm(m−1)/32,
    Cov(W,B) = n(m−η)μ/32.
For m≥2 the exact correlation approaches 1/sqrt(π−2), above it for sufficiently large even n and below it for sufficiently large odd n. More precisely, with σ=+1 for even n and −1 for odd n, the relative correction is σ(4−π)/(4(π−2)m)+O(m^(-2)). Use the binomial central formulas μ=m·2^(-m) binom(m,m/2) for m even, μ=m·2^(1−m) binom(m−1,(m−1)/2) for m odd and Stirling expansion. The correlation concerns W and B; the even-order actual balancing distance has a separate sign-count correction.

The sign statistic is exactly uncorrelated with both even statistics by reversal, and
    Var(Z) = n [1−P(X_i=0)−μ²/m].
Indeed the one-edge Walsh coefficient of sgn(X_i) is μ/m, so two signs have covariance −(μ/m)² on the common arc. These are finite identities, not joint independence.

**Replay.** Enumerated all 33,866 labelled tournaments of sizes 2 through 6, checked the four variance/covariance formulas by direct totals, and compared 120 mixed-moment cases (absolute, square, quartic and sign reads) against the graph sum.
