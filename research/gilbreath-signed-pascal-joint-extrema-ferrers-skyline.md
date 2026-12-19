# Joint sharp Pascal coefficients form a Ferrers skyline

In the [freely signed triangle](https://github.com/eliottcassidy2000/math/blob/599f88df34ecd76e72c553ea0d4421953f5cb8a4/research/littlewood-gilbreath-signed-pascal-sharp-coefficient-probability.md), let n≥1 be the number of folds and w_i the coefficient of top entry i, for i=0,…,n. Choose the comparison signs independently and uniformly. The single-coordinate result is Pr(|w_i|=binom(n,i))=2^(−i(n−i)). That is not an independent family of events.

For a set I={i₁<⋯<iₖ}, put i₀=0 and define

    E(I) = Σ_{a=1}^k (i_a−i_{a−1})(n−i_a).
    Pr(all marked coefficients reach absolute maximum) = 2^(−E(I)).

Given this joint event, the phase-normalized signs (−1)^(n−i) sign(w_i) are constant on each consecutive run of I, and their run values are independent fair signs. In particular, for i<j the joint probability divided by the product of marginal probabilities is 2^(i(n−j)). Neighboring marked coefficients always reach their signed extremes with opposite signs.

## Why the exponent is an area

The single-coordinate proof forces equal signs between neighboring comparison nodes of every layer in its path rectangle. Label a unit diamond by the two step counts (a,b) at its upper vertex, where a counts steps to the right and b to the left. Its two interior signs are required equal for endpoint i exactly when 0≤a<i and 0≤b<n−i. Multiple marked endpoints therefore require precisely the union of the integer rectangles [0,i)×[0,n−i). Each such diamond is a distinct adjacent equality on a single layer. All selected equalities on a layer form a subgraph of a path, hence each contributes one independent binary constraint; the constraints on different layers are disjoint. The union forms a Young staircase whose width strips have sizes i_a−i_(a−1) and heights n−i_a. Its area gives the formula. The overlap for i<j is the rectangle [0,i)×[0,n−j).

The Young diagram here counts equality constraints; it is a different marking of the step-count grid from the [tournament and parity staircase](https://github.com/eliottcassidy2000/math/blob/ba24124deeaf2003b5f882c5ef52b248efd29595/research/gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md), where occupied cells are selected by a no-carry test. Neither count can be substituted for the other.

## Why runs, rather than individual endpoints, carry the sign

An extremal coefficient has the normalized sign of any of its paths. Adjacent marked endpoints can take paths through the very same last comparison node, so their normalized signs agree. In the last comparison layer the endpoints of a consecutive run use one connected interval of nodes under the forced equalities. Distinct runs use disjoint components; no other marked endpoint connects them. Conditional on all earlier rows and on the joint extremum event, the sign on each last-layer component is independently fair. Multiplying by the earlier path factors proves the stated joint sign law.

For the [adjacent transfer bound](https://github.com/eliottcassidy2000/math/blob/2303292d4f55b43047dc73cac873c7eba18141e2/research/gilbreath-sharp-adjacent-transfer-binomial-amplification.md), equality for the absolute response |w_i−w_(i+1)| is equivalent to both coefficients reaching their extrema with opposite signs. Thus among free sign sheets the exact fraction achieving the full transfer bound is 2^(−i(n−i)−(n−i−1)). For n=4 at i=1 this is 1/32, not the product 1/128 of the two independent marginal estimates.

An independent exhaustive propagation enumerated 33,866 sign sheets at depths 1–5 and checked the full magnitude-event counts and normalized sign distributions for all 124 subsets across those depths. These are probabilities on free sign sheets, not on consecutive-prime windows. There is no assumption that actual prime signs are fair or independently sampled.
