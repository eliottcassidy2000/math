# Circular transport gluing is exact weighted partition for symmetric two-radius charts

This extends [Shannon's three-chart circular obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/42e821f95cc84bc7afd3d2a9c9d2b8f9d1a365b4/sources/project-zeros-circle-transport-and-three-chart-obstruction.md). It keeps a common window and the circle cost c(x,y)=|x−y|(2R−|x−y|). Here is an arbitrary-size symmetric family where the gluing excess is exactly a weighted partition discrepancy, even allowing completely fractional couplings. The pairings in this model are free; the theorem does not replace the coupling fixed in the Lean source.

Use [-R,R]. Chart i has mass four, one unit at each of ±a_i,±b_i, where 0<a_i<b_i≤R, and the radius intervals [a_i,b_i] are pairwise disjoint. Set w_i=b_i−a_i. Let P be the sum of the independently optimal two-chart transport costs over all unordered chart pairs. Then the best joint coupling costs exactly

    P + 4 min_(A⊔B=all charts) [ Σ_(i<j∈A) w_i w_j + Σ_(i<j∈B) w_i w_j ].

Equivalently the excess is W²−2Σ w_i² + min_(A⊔B)(Σ_A w_i−Σ_B w_i)², with W=Σw_i. The three-chart example below remains frustrated despite every chart being symmetric about the common center. By contrast if each chart has just two centered equiprobable atoms ±a_i, the common sign coupling attains all pairwise optima and there is no gluing excess.

## Synchronize signs, then solve the remaining radial comparisons

Put f(d)=d(2R−d). For radii a,b≤R,

    f(a+b)−f(|a−b|)=4 min(a,b)(R−max(a,b)) ≥0.

Thus for any joint coupling of radii, giving every chart the same independent uniform sign restores the desired marginal symmetries and minimizes each physical pair cost at once among sign lifts of that radial coupling. The effective optimization is exactly over the choice of lower/upper radius in each chart, with both choices equiprobable.

Assume [a_i,b_i] lies left of [a_j,b_j]. For these two disjoint intervals the sum of the two parallel costs minus that of the two crossed costs is 2 w_i w_j, by expanding the concave quadratic f. Thus the preferred two-chart coupling exchanges the binary choices (lower to upper and upper to lower). For any joint law with uniform binary marginals, the total mass in the lower/lower and upper/upper cells must be evenly split between those cells, and similarly for the two crossed cells. Relative to the preferred pair total, the mass-four penalty is exactly 4 w_iw_j times the probability of equal binary choices. Summing gives the expectation of the uncut edge weight of the complete graph with weights 4w_iw_j. Every expectation is at least the smallest uncut weight of a deterministic choice vector. Conversely the mixture of a minimizing vector and its global complement is unbiased at every chart and attains that lower bound. An independent common sign realizes the total cost in the original charts. Thus splitting more finely cannot improve the optimum. With unit atoms the attaining four equally weighted rows are already integral.

Expanding the two within-part sums gives the discrepancy formula. In particular for n equal-width charts of width w, the optimum partitions as evenly as possible and the excess is 4w²[binom(n,2)−floor(n²/4)]. The mechanism is a weighted rank-one cut problem on the chart graph, not a cycle-length coincidence.

## A symmetric three-chart witness

With R=6 and the radius intervals [1,2], [3,4], [5,6], all three charts have the same mass four and mean zero. Their pairwise minima are 76,124,76, summing to 276. Keeping the three anti-matchings simultaneously would require three binary choices to be pairwise opposite. The optimum is 280, attained by keeping two crossed and one parallel matching. The excess four is forced for every fractional lift.

This supplies an arbitrary-size circular-cost companion to the [sharp change of moment optimizer across exponent two](./project-zeros-sharp-subquadratic-transport-moment-transition.md). The [shared physical comparison graph](./gilbreath-tight-reserve-simple-query-majority-threshold.md) and the [common group action on reciprocal fibers](./exponential-integral-platonic-pole-stabilizer-ranks.md) are distinct examples of reusing a single named global choice instead of separately minimizing pairwise.
