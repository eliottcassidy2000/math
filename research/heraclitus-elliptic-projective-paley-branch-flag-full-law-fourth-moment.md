# The all-orbit Paley trace law does not see a single branch flag

[Kaczynski’s projective Gram](https://github.com/eliottcassidy2000/math/blob/8ec7a665a434ce495cdad6d317ddfbbd3f3415cd/research/elliptic-projective-paley-all-orbits-gram.md) shows the genus-one second moment is unchanged when conditioning on a named point being a branch point or not. In genus one **the entire twist-symmetrized trace distribution** is unchanged. On the same all-orbit family, conditioning a named fiber to split gives the exact density weight 1−a/q in trace a, despite the varying number of rational branch points. The first new numerical check is
```
E[a⁴] = 2q²−3−1/q,
E[a³ | split reference] = −2q+3/q+1/q².
```
The comparison is local over an odd finite field; it gives no new rational-rank or BSD result.

## Why a single branch flag is invisible

Choose a reduced degree-four rational branch divisor uniformly and choose its two quadratic twists equally. Equivalently count degree-two covers onto one **fixed** projective line with the inverse-automorphism weights: each divisor gives two covers, and every cover has exactly the two deck automorphisms. Fix an elliptic curve E over the field; its unpointed automorphism group has order |E(F_q)|·|Aut(E,0)|. Every degree-two map from it is the quotient by one involution P↦Q−P with Q∈E(F_q), followed by an identification of that quotient with the fixed line. The quotient is genus zero with a rational point. Every Q gets the same |PGL₂(F_q)| choices. Hence the induced weight of E is proportional to 1/|Aut(E,0)|, the classical weighting behind [Birch’s moments](https://doi.org/10.1112/jlms/s1-43.1.57).

Let r_Q count the rational fixed points of P↦Q−P. The identity Σ_Q r_Q=|E(F_q)| is exact: each rational P contributes once to Q=2P. Identification with the target line distributes the rational branch images uniformly. Thus, **for each E**, the probability a named rational target is branched is 1/(q+1). This proves equality of the full laws with and without the branch flag, not just equality of even moments. Given Q, the number of split nonbranch fibers is (|E(F_q)|−r_Q)/2. Averaging over Q and target coordinates gives split probability (q−a)/(2(q+1)). Since the twist-symmetric mean trace is zero, normalization gives the claimed weight 1−a/q. This differs from conditioning on a prescribed orbit type, where [the tilt denominator is q+1−r](https://github.com/eliottcassidy2000/math/blob/ae17f4a97d28ac86fb96123b9097420cb66f6393/research/lagrange-elliptic-paley-five-branch-type-moment-dictionary.md).

## Direct fourth moment on the projective sign board

For a squarefree binary quartic F let h(x)=χ(F(x)) at the q+1 rational projective points. An even product of signs is independent of the chosen scalar representative of F and of projective representatives. There are N=q⁴−q² branch divisors. For sums over those divisors, the distinct-site pattern entries are:
```
pattern       signed sum
4             q⁴−q³
3,1           1−q
2,2           q⁴−2q³+2q²−2q+1
2,1,1         3−2q
1,1,1,1       6−q²
```

For all-even patterns, these count divisors avoiding one or two points; their generating functions are (1+u)^(1−j)(1−qu²)/(1−qu), where j is the number of avoided points. For odd sites, use the squarefree indicator Σ_(D²|F) μ(D), writing F=D²G with homogeneous G and summing nonzero G before dividing by q−1. D must avoid every probed site. With degree-four residual G, up to four site evaluations are independent and an odd character sum vanishes. With degree-two G they are independent at up to three sites. With constant G the residual sign product is one after dividing by q−1, and the polynomial Σ μ(D) avoiding j rational sites is (1−qu)/(1−u)^(j−1). Its degree-two coefficients give 1−q, 3−2q, and 6−3q for two, three, and four sites.

The only remaining term is four distinct sites with degree-two G. Move one site to infinity. The four values of a quadratic lie in a hyperplane whose four relation coefficients are nonzero, with square product: Lagrange interpolation relates the leading coefficient to the three finite values, and the product of the denominators is minus the Vandermonde square. Additive-character orthogonality applied to that relation gives a sum (q−1)q for the product of the four quadratic signs. In detail, the zero additive frequency gives zero; each nonzero frequency gives the fourth Gauss-sum power q² times the square character of the coefficient product, divided by q. There are q−3 choices of linear D avoiding the marks, each with Möbius sign −1. Thus the additional term after scalar division is −q(q−3), giving 6−q².

Finally weight the five rows by m, 4m(m−1), 3m(m−1), 6m(m−1)(m−2), m(m−1)(m−2)(m−3), with m=q+1. The sum is N(2q²−3−1/q). The anchored third moment follows by the exact tilt and twist symmetry. Direct monic cubic and quartic enumeration at q=3,5,7,11,13,17,19 matches all of these moments.
