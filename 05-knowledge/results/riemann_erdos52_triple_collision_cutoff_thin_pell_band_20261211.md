# Three-way product collisions stay away from their cutoff for almost all widths

2026-12-11. The [exact Pell cutoff](https://github.com/eliottcassidy2000/math/commit/81180d18adfb095ab3ef81e4878cbca720d27804/05-knowledge/results/riemann_erdos52_first_triple_product_pell_cutoff_20261211.md) singles out three exceptional sequences at the maximum possible translation B_H=floor((H−2)^2/8). A growing band around that cutoff is still sparse when counted over the width H.

Fix Y large and 1≤T≤cY for a sufficiently small absolute c. Among integer widths Y≤H≤2Y, the number for which a product has at least three representations at some translation B_H−TH≤N≤B_H is at most

    O( (T+1) √(TY) log(2TY) ).

The number of pairs (H,N) with such a triple is at most
O((T+1)^2 √(TY) log(2TY)). In particular, for any fixed ε>0 almost all widths in [Y,2Y] have no triple representation within depth Y^(4/3−ε) below their universal cutoff. This is a distinct three-way threshold statement, not an assertion about the distribution of two-way losses near their own higher cutoff.

## Strip geometry reduces to a thin Pell family

In this strip, if c is small, the [two-pair endpoint inequality](https://github.com/eliottcassidy2000/math/commit/2d571a73b56f9fa0e7c7631a5efa7c1a5b30ac4d) precludes any offset-sum separation at least three: that would force N≤(H−3)^2/12. Three representations therefore have three consecutive offset sums. Write the outer pair as (a,a+J) and shift the origin by a, so its translated product is (N+a)(N+a+J). The other offset sums in this shifted chart are J−1 and J−2. Their offset products are N+a and 2(N+a), respectively.

With d and e the nonnegative differences of those two pairs, this gives

    J²−2d²=2−e²,     N+a=((J−1)²−d²)/4,
    e²=(J−2)²−8(N+a).

From the lower constraint on N, e≪√(TY), J=H−O(T+1), and 0≤a≤H−J≪T+1. Indeed (J−2)²≥8(N+a) while J≤H; the competing J near zero is impossible since N is of order H². Thus J is in [Y/2,2Y] after decreasing c if necessary. For a fixed (J,d,e), there are O(T+1) admissible widths and O(T+1) offset origins a; once a is fixed the translation N is determined. This accounts for the two outside factors in the claims.

## Only O(Z log Z) Pell points in the thin direction

For each integer e≤Z, with Z a constant times √(TY), N_e=2−e² is nonzero. The real quadratic ring Z[√2] is norm-Euclidean: rounding the two coordinates of a quotient leaves errors bounded by 1/2 and absolute norm at most 1/2. Thus its integral ideals factor uniquely. The number of ideals of norm |N_e| is at most τ(|N_e|), since an exponent at a rational prime has at most two split-prime slots and gives at most its exponent plus one choices (an inert or ramified prime has no more). Every solution J+d√2 counted here is a generator of one of these ideals, and lies in a fixed-ratio positive interval comparable to Y. There are O(1) such generators per ideal: any positive unit larger than 1 is bounded below by 1+√2, as follows by comparing its two conjugates, which have product ±1. Consequently the count of possible (J,d,e) is at most a constant times Σ_(e≤Z) τ(|2−e²|).

Here the divisor average has a simple log bound. The bounded exceptional e=0,1 can be ignored. For e≥2 every divisor pair of e²−2 contains a divisor d≤e≤Z. If ρ(d) counts roots of x²≡2 mod d, it follows that

    Σ_(2≤e≤Z) τ(e²−2) ≤ 2 Σ_(d≤Z) ρ(d)(Z/d+1).

For odd prime powers Hensel lifting gives 0 or 2 roots according to the real character χ_8; at 2 there is one root mod 2 and none at higher powers. In convolution notation this gives ρ(n)=Σ_(h²|n) μ(h)(1*χ_8)(n/h²). The function 1*χ_8 is nonnegative with summatory function O(X), since
Σ_(b≤X)χ_8(b) floor(X/b)= X Σ_(b≤X)χ_8(b)/b + O(X)
and the character partial sums are bounded. Summing over h² and using nonnegativity bounds Σ_(d≤Z)ρ(d) by O(Z); partial summation bounds Σ_(d≤Z)ρ(d)/d by O(log(2Z)). Hence there are O(Z log(2Z)) Pell points. Together with the strip geometry this proves both counts.

For fixed T, the strip result enlarges the exact logarithmic Pell endpoint family to a bound O(√Y log Y) for all widths with triples within O(Y) of the cutoff. It leaves open the actual growth in that wider band and the behavior at the Y^(4/3) crossover.
