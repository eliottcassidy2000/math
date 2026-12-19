# Pendant smoothing beats the orientation price on every bicyclic core

Generalize [Littlewood's strict example](https://github.com/eliottcassidy2000/math/blob/60c0a30953657040f2f624b40297b188d6816c17/research/littlewood-phase-reset-pendant-path-beats-orientation.md). Take any connected simple bicyclic graph of minimum degree two, with pairwise coprime labels, and let p be its smallest label. At **any** vertex with label r, attach a path r–q–b, where 1<q<p and q,b are coprime to each other and to the old labels. For b sufficiently large, the exact unrestricted extra reset span is q−1, with unique correction [q] up to positive rescaling. The cheapest orientation still costs p−1. Hence the gap can be arbitrarily large; attaching an unlabeled tree does not change the core obstruction for orientation, but its labels can dramatically change the positive-polynomial answer.

## A residue-balanced smoothing lemma

Write [u]=(1−z^u)/(1−z). If P is a nonnegative real polynomial divisible by [p] and M≥deg P, then
```
(1−z^M) P(z)/(1−z^p)
```
is coefficientwise nonnegative as a formal series. Indeed let A_n be the sum of coefficients of P through n in its residue class modulo p, taking A_n=0 for negative n. The output coefficient is A_n−A_(n−M). For n<M the second term vanishes. For n≥M the first is the full residue sum. Those full sums are equal because reduction modulo z^p−1 is a scalar multiple of [p]. The second term is only a partial sum in another residue class, so it cannot exceed that total. In applications below the ratio is a polynomial; the lemma alone asserts coefficientwise positivity even if a residual positive periodic tail has not been canceled elsewhere.

## Application

By the [bicyclic core orientation](https://github.com/eliottcassidy2000/math/blob/d5144818b6ac43a4847e59e709321e4fc2b0ab8f/research/gauss-edge-product-phase-reset-bicyclic-core.md), A=Q_core[p] is nonnegative. The attachment gives
```
Q_new = Q_core · (1−z^(rq))/(1−z^r) · (1−z^(qb))/(1−z^q).
```
Consequently Q_new[q]=(1−z^(qb))P/(1−z^p) with P=A(1+z^r+...+z^((q−1)r)). This P is nonnegative and divisible by [p], so any qb≥deg P suffices. The expression is a polynomial because the root union polynomial Q_new is a polynomial.

The first active denominator of Q_new has label q (b is a leaf); all edge products and other active labels are at least q. Thus Q_new=1−z+O(z^q). For a multiplier of degree less than q−1, normalize its constant coefficient positive, then the initial terms force its coefficients to be nondecreasing and the next coefficient is negative. At degree q−1 the same argument applied in reverse using palindromicity forces all multiplier coefficients equal. The [orientation-price formula](https://github.com/eliottcassidy2000/math/blob/b4a0b1f22304747ac92faa11a891dd8ac531135e/research/euler-edge-product-reset-exact-orientation-price.md) only drops the positive excess when the first core vertex is deleted, giving p−1.

## Short finite example with one extra path step

In the same K4-minus-edge core with labels 5,7,11,13 and absent edge 11–13, attach 5–2–3–17. Direct exact multiplication finds deg Q=333 and min coefficient of (1+z)Q equal to zero. The exact reset span is 335 (orientation gives 338). For reproducibility, calculate Q to its known degree via
```
Q = (1−z) · Π_edges(1−z^(a_u a_v)) · Π_vertices(1−z^(a_v))^(1−deg(v)).
```
Multiply numerator factors high-to-low, and divide by each denominator factor via a forward accumulated sum at its stride. Add the shifted copy of Q and check all 335 coefficients. Since the linear term of Q is −1, one unit is necessary. This box is smaller than the large-leaf sufficient condition, which is not claimed necessary.
