# The exact error versus query frontier for the Ferrers seam bit

Use the [binary-batch seam law](https://github.com/eliottcassidy2000/math/blob/7b9ab64eaf6679ad1d047c624a3df68beefd230e/research/gilbreath-ferrers-one-bit-seam-and-bayes-risk.md), with high-batch density rho in (0,1), low density q=1−rho, and the limiting random-successor distribution. We can request the orientation bit on selected observed gaps and otherwise make the optimal guess. The exact frontier is a piecewise-linear curve with explicit breakpoints.

Let x=max(rho,q²), z=min(rho,q²), and K=rho q/(1−rho q²). In separation class d≥1 the total ambiguous mass is K(x^d+z^d); the error mass without any query is K z^d. Indeed the two carry masses at fixed d and row i are proportional to (rho q²)^i x^d and (rho q²)^i z^d. Thus every ambiguous gap at that d has the same individual error probability z^d/(x^d+z^d). When x>z this decreases strictly with d: the first bit budget should go to the nearest exponent reversals, not the largest numerical gaps.

If we query all classes through d=D, with zero included as no queries, the total query cost and residual error are
```
Q_D = K [ x(1−x^D)/(1−x) + z(1−z^D)/(1−z) ],
E_D = K z^(D+1)/(1−z).
```
For an average budget between successive Q_D, randomize queries proportionally in the next class. These line segments are optimal: for any gaps whose unqueried error probabilities are ordered, transferring an equal amount of query probability mass from the lower benefit to the higher cannot increase error. Equivalently the line with slope minus the marginal class error supports the entire achievable region. At x=z every ambiguous gap is fair and the frontier is the straight line E=max(0,E_0−Q/2).

The fair density rho=(3−sqrt(5))/2 also uniquely maximizes the unqueried error across all densities, not merely the uncertainty on each paired gap. On rho≤q², E_0=rho²/(1−rho q²), strictly increasing because rho<1/2 and its derivative has numerator rho[2−rho q²−2rho²q]>0. On rho≥q², E_0=q³/[(1+q)(1−(1−q)q²)], strictly increasing in q for q≤(sqrt(5)−1)/2: the first quotient q³/(1+q) increases and the remaining denominator decreases for q<2/3. This establishes the peak at the common endpoint. This is a randomized expected-cost tradeoff for a synthetic observer, not a cryptographic or prime-gap claim.
