# Rational dependence on the pinned root cannot produce infinitely many integral witnesses

The [five-adic affine obstruction](./hadamard-pollock-pinned-affine-five-adic-obstruction.md) excludes rational affine formulas for four tetrahedral indices, with the fifth fixed at m and total index 5m. Its implication is stronger than an exclusion of a linear ansatz: **there is no fixed finite bank of rational-function formulas in m that produces infinitely many positive integral pinned witnesses.**

Indeed write any rational function f over Q as P+R/Q by polynomial division, with P rational polynomial and deg R<deg Q. Choose a common denominator B for the coefficients of P. At every integer input P is in (1/B)Z, so f can be an integer only if R/Q also belongs to (1/B)Z. Beyond an effectively bounded input, |R/Q|<1/B; if R is nonzero, it is also nonzero beyond its last root. Hence a nonpolynomial rational function is integral at only finitely many integer inputs. This remains true on arbitrarily thin or nonuniform progressions. An explicit height cutoff for R/Q, with q=deg Q and leading coefficient a, is obtained by taking m beyond both 2 sum_{j<q}|Q_j|/|a| and 2B sum_j |R_j|/|a| (and 1). These ensure |Q(m)|>|a|m^q/2 and |R(m)/Q(m)|<1/B.

If all four formulas produced positive integral witnesses on infinitely many positive m, the preceding lemma would force each to be polynomial. Positivity and the value bound F(x_i)≤m³ imply x_i<2m for every witness, so each polynomial would have degree at most one. The affine obstruction then applies.

## Why Pell survives

In the 75-seed example one ratio is fixed, but another marked coordinate is extracted from the Pell state, with 7L²=24(m/3)²−825. It is not a rational function of m: the quadratic on the right has simple roots and so cannot be a square in Q(m). The fixed ratio and the nonlinear state are distinct kinds of data; discarding the latter is precisely what the no-section result forbids. This also leaves open parametrizations in an auxiliary variable with a nonlinear root coordinate, and says nothing against affine formulas in a chart with a moving singleton or total.

Contrast the [square-root radius penalty for shifting the singleton](./pollock-pell-unit-motion-square-root-height-gap.md): that is a restriction on heights of individual repaired packets, while this is a restriction on how unshifted packets can depend on their integer root.
