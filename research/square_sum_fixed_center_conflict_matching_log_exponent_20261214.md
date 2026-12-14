# Macroscopic composite gaps improve physical square-sum matchings

Fix a positive integer center C with 2C nonsquare. For every fixed α>2 log 2−1 (approximately 0.38629), the actual port graph through root height M contains
```
Ω_(C,α)(M/(log M)^α)
```
vertex-disjoint conflicts. In particular the height of an induced subdivided r-star at that center is at least
```
r² + c_C r²/(log r)^(2/5)
```
for large r. This improves the [split-prime-gap logarithmic loss](https://github.com/eliottcassidy2000/math/blob/55dde405207c5766612b3102fc3d6c4cde1252a0/research/square_sum_fixed_center_polylog_conflict_matching_20261214.md). It gives no leading coefficient strictly above 1 and assumes no periodicity.

## A linear edge supply, without requiring one gap prime

Let D=2C and X=floor(M/21). Use every integer gap d∈[X/9,X/8] coprime to 2D and every root a∈[X,2X] with a odd and a²≡D mod d. Set
```
b=(a²−D−d²)/(2d),    z=b+d.
```
It follows that b is integral, a²+b²−z²=D, and for large X, 3X≤b≤21X. Thus endpoints are on disjoint sides. Different choices (a,d) yield different physical edges because z is the unique positive square root for a,b, making d recoverable.

Let ρ(d) be the number of square roots of D mod d, set to zero when gcd(d,2D)>1. Every named root mod d has exactly one odd lift mod 2d, and the interval [X,2X] contains at least three representatives of that lift. The number of edges is therefore bounded below by a constant times Σ_(X/9≤d≤X/8)ρ(d). This sum is asymptotic to c_D X(1/8−1/9), with c_D>0. Indeed ρ has Euler factor (1+p^(−s))/(1−p^(−s)) at the good primes split in Q(√D), 1 otherwise. Its Dirichlet series is ζ(s)L(s,χ)/ζ(2s) with positive finite corrections at primes dividing 2D, where χ is the primitive quadratic character of Q(√D). The hyperbola argument for 1*χ gives a positive linear main term and O_D(√X) error; convolution with μ on the square indices costs O_D(√X log X), and the finite corrections have absolutely summable coefficients weighted by n^(−1/2). This is the same local-root-sum mechanism as in the [growing parabolic band](https://github.com/eliottcassidy2000/math/blob/9dab423a0e32afc849d55aa9427b06fc18480a46/research/square_sum_center23_growing_parabolic_band_count_20261214.md). Counting composite gaps as well is what upgrades M/log M edges to Ω_C(M). Neither side is assumed to have distinct endpoints yet.

## Prune on both sides using clustered divisors

For a fixed left root a the neighbors are indexed by distinct divisors d=z−b of a²−D in [X/9,X/8]. For a fixed right root b they are indexed by distinct divisors z−a=b+d−a of b²−D, all in [X,22X]. Both intervals are covered by an absolute number of multiplicative e-windows. Consequently each vertex degree is bounded by an absolute constant times Hooley's Δ(n²−D). By [Nair–Tenenbaum, Corollary 4](https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf#page=7), for each fixed t>1 their t-th moments on the two macroscopic intervals have total
```
O_(C,t)(M (log M)^(2^t−t−1+o(1))).
```
The polynomial n²−D is irreducible and has no fixed prime divisor since its values at 0 and 1 differ by one. The right interval can be subdivided into a bounded number of comparable windows to fit the theorem's length conditions. The subpower factor in the cited moment is (log M)^o(1).

Choose t>1 so close to 1 that (2^t−t−1)/(t−1)<α; the limit is 2 log 2−1. Delete vertices of original degree greater than (log M)^α on **either** side. The number of incident edges lost is at most the displayed moment divided by (log M)^(α(t−1)), which is o(M). Thus Ω_C(M) edges remain with maximum degree at most (log M)^α. Greedy matching removes at most twice this many edges per chosen edge, giving the asserted lower bound. Taking α=2/5 and applying r≤M−Ω_C(M/(log M)^(2/5)) with M=floor(√(H+C)) gives the height claim. When M≥2r the height claim is immediate, and otherwise log M and log r are comparable.

The [square-sum endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) keeps actual endpoints separate from residue incidences. Here the same distinction matters twice: the residue root gives a genuine physical edge only after the factor-window check, and many genuine edges still do not count as a matching until high-degree endpoints have been charged.
