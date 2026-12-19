# Entrywise inversion is invisible to every all-unit minor through cap five

This is an ordinary Z₂ lattice-chart result extending [Hadamard's mod-four rectangle read](https://github.com/eliottcassidy2000/absolute-shtuka/blob/02e65b37e86164d22b27ef2fe3f5ae6bdc33521d/sources/hadamard-project-zeros-cap-two-tournament-rectangular-holonomy.md) and [Gauss's ternary radius law](https://github.com/eliottcassidy2000/math/blob/c4c1d18d12a80c769472deb00e7c577481e9fb11/research/gauss-cap-one-ternary-chart-short-cycle-exact-information.md). Let X have only odd unit entries, and let X^∨ be its entrywise reciprocal, not its matrix inverse. Every named minor has the same valuation in the two charts **after clipping at five**. All 2×2 minors in fact agree in valuation exactly. A 3×3 minor can first separate the charts at cap six, and this is sharp even if *every* smaller or larger minor is supplied at cap five.

## Proof of the universal cap-five invariance

For any square minor, normalize its first row and column to 1 by unit row and column scalings. This changes no determinant valuation; doing it before taking reciprocals simply applies inverted scalings on the other chart. At size ≥4, subtract the first row from each remaining row and expand down the first column. The determinant is 2^(size−1) times the determinant of the normalized interior block (X_ij−1)/2. Every odd unit is its own inverse modulo 8, so the two interior blocks agree modulo 4. The full determinant valuations thus agree after clipping at size+1, which is at least five.

At size 2, reciprocal substitution multiplies the determinant by the inverse of the product of all four entries and a minus sign. Size 1 is immediate.

At size 3, write the normalized bottom-right square as (a,b;c,d), and set U=(a−1)(d−1), V=(b−1)(c−1), D=U−V. Up to a unit factor the reciprocal determinant is bcD+(bc−ad)V. If V=0, or v₂(D)≤v₂(V), there is nothing to check: the correction is zero or has valuation above that of D. Otherwise U and V have the same valuation, at least two.
* If v₂(V)≥4, the correction is divisible by 32.
* If v₂(V)=3, each diagonal pair has valuations (1,2) in either order for its entries minus one. Hence ad≡bc≡3 mod 4 and the correction is divisible by 32.
* If v₂(V)=2, all four entries are 3 mod 4 and the correction is divisible by 16; this suffices when v₂(D)=3. If v₂(D)≥4, write a−1,d−1,b−1,c−1 as twice four odd numbers. Their opposite products agree mod 4 by D≡0 mod 16. For two odd numbers the product mod 4 determines the sum mod 4 (product 1 gives sum 2; product 3 gives sum 0). Therefore their opposite sums agree mod 4 too, giving ad≡bc mod 8. Now the correction is divisible by 32.

These cases prove the claim even when a determinant vanishes (infinite valuation).

## A sharp, nonsingular 3×3 example

Take
```
X = [[1,1,1],[1,3,5],[1,5,41]].
```
Its determinant is 64, of valuation 6. The normalized reciprocal determinant has numerator 25·64+(25−123)·16 = 32, over denominator 3075, and hence has valuation 5. So cap six returns 6 versus 5. The charts are not related by row and column unit gauge: they are already anchored, and 3 and its reciprocal differ modulo 16. They have identical 2×2 determinant valuations at *all* precisions.

This also applies to the marked ordinary lattice comparison: with identity basis and unit outsiders, any weighted-row determinant is a named square minor times the prescribed row-scale power. Nonnegative row shifts and taking minima cannot split identical cap-five tables. Mark the three-row corner in the example and scale every competing row by 2^6; clipping its normalized index at 6 gives the two different readings. This concerns the ordinary chart and ordinary row shifts, not a construction of a new action in the released Lean proof.

Related distinctions: the [sparse mod-four radius law](https://github.com/eliottcassidy2000/math/blob/b864085e97fa713cc0a58e6a362161156bd5850d/research/cap-two-sparse-tournament-cycle-holonomy.md) requires support plus short-cycle bits; the [two-lattice missed bit](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) is a different missing mixed direction; the [rectangular tournament gauge](https://github.com/eliottcassidy2000/math/commit/525422d7cb8b6945bb755e1e00296a4d3450cfde) is what anchors the local unit normalization. Here every rectangle agrees numerically and the first separation is a triple comparison one dyadic level deeper than cap five.
