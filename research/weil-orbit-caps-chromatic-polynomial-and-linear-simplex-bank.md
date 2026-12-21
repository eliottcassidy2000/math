# The simplex orbit caps realize every connected chromatic polynomial

Take the [full-simplex orbit-bank model](https://github.com/eliottcassidy2000/math/blob/ed3225827d0e0bb761866cd0013c5898a93aa70e/research/weil-arithmetic-tensor-orbit-caps-force-full-simplex.md), with d≥2, mass m≥d+1, odd n≥4m−5. Instead of using all three pair caps on every coordinate pair, put them only on the edges of a connected simple graph H on d labeled coordinates. Keep all d axis caps. Use the **same reference simplex** as before. This gives two exact results.

1. The nonconcentrated passing measures are in bijection with a translate, a common sign, and a partition of the vertices of H into nonempty independent sets. The minimum number of occupied sites is χ(H)+1. More precisely, if P_H(q)=Σ b_k (q)_k is the chromatic polynomial in the falling-factorial basis, there are exactly 2n^d b_k passing measures on k+1 sites, plus n^d concentrated ones.
2. Add just **one** additional cap on x₁+⋯+x_d and use a spanning tree for H. The passing measures are then exactly the original full simplexes and point masses. Thus **4d−2 caps suffice**, rather than d+3 binom(d,2). At dimension ten this is 38 instead of 145.

This is about a formal Fourier comparison register, not about attaining caps from primes or proving Gilbreath.

## Why the graph reads its color classes

The earlier axis-cap lemma puts m−1 units on a majority coordinate value and allows a single unit shifted by ±1. Subtract the majority values, and use the earlier exact edge classification: both axes are inactive, or both are active with equal signs and name different atoms. Connectedness forces activity and sign to agree globally. Thus in the active state, coordinates naming the same atom form independent sets; conversely any independent-set partition satisfies every edge. With common sign σ, a block B of the partition corresponds to one atom at σ·1_B, with 1_B the coordinate indicator vector. The remaining m−k atoms sit at zero, which is always occupied since m>d. Majority values, sign, and the partition can all be read back uniquely. For q labeled colors each partition into k blocks has exactly (q)_k color assignments, proving the coefficient formula.

In particular the C5 bank allows support sizes 4,5,6 with untranslated, fixed-sign multiplicities 5,5,1. For the Petersen graph they are support sizes 4 through 11 with multiplicities 20,520,2244,2865,1435,315,30,1. The edge graph matters: both have chromatic number three, but the shape counts separate them.

## Why one sum replaces the missing pair checks

The sum form projects an active candidate to the nonnegative block sizes and m−k zeros, up to common sign and translation. The total of the projected entries is d. The reference projects to d ones and m−d zeros.

Write λ(t)=2−2cos(2πt/n). On integer t in [−d,d] its successive differences are strictly increasing: the second differences at interior integers are 4(1−cos(2π/n)) cos(2πt/n)>0 because |t|≤d−1<n/4. If a projected entry s≥2 occurs then some entry is zero. Replace the pair (s,0) by (s−1,1). For any other entry z the sum λ(s−z)+λ(−z) cannot increase upon this inward shift, by discrete convexity. The pair's own term drops strictly from λ(s) to λ(s−2), since d<n/2. Repeating ends at the reference vector; every original repeated mark had strictly larger deficit. The concentrated state still passes. The reference sum has nonzero Fourier magnitude, and the new sum form lies on a distinct inversion orbit even for d=2. With d axes, 3(d−1) tree checks and one sum, the count is 4d−2.

## Archive links

- [Frobenius affine graph chromatic polynomial](https://github.com/eliottcassidy2000/math/blob/e0eb2c05a8ff39fa87c281afc9828a1666fa9053/05-knowledge/results/kaczynski_frobenius_affine_degree_graph_chromatic_polynomial_20261211.md): the polynomial can now be read from support-size counts in a different register, with falling-factorial coefficients appearing directly.
- [Native middle counts at a Gilbreath cut](https://github.com/eliottcassidy2000/math/blob/eb5656fde6a075d02d0998270d5c6184b6daef83/research/hardy-gilbreath-native-cut-counts-unimodular-orbit-selectors.md): keeping multiplicity retains more than mere feasibility. Here the difference between a witness and its count recovers the whole graph polynomial rather than just χ.
- [Odd-prime two-apex tensor](https://github.com/eliottcassidy2000/math/blob/80ded4d2d31ea96c8d7f9d1deded57d5d48e9c64/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md): projections preserve named addresses only when the readout model keeps them. The tree marks keep sign and activity, and the sum supplies exactly the missing distinctness condition.

Petersen replay: use vertices 0,…,4 for the pentagon and 5,…,9 for the star. Its edges are (i,i+1 mod 5), (i,5+i), and (5+i,5+(i+2 mod 5)). To count, give vertices in order either an existing allowed block index or the next unused one; record the number of blocks at the terminal vertex. This restricted-growth recursion counts unlabeled partitions directly.
