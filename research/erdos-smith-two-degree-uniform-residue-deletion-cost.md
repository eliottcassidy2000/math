# Exact two-degree deletion cost for any odd Smith denominator

Combine the [two-degree site threshold](https://github.com/eliottcassidy2000/math/blob/e3d1882df68f694060f27c64349382eed03b496e/research/erdos-smith-two-active-dense-bank-site-threshold.md) with the [denominator-three deletion count](https://github.com/eliottcassidy2000/math/blob/6d8feb12f2948fa6e643d9c9a652f9cc0b50d66b/research/erdos-denominator-three-two-active-degree-exact-budget.md). Let D≥3 be odd, k=Dm with m≥2, and assume the original masses exceed D. The original half-load vector is integral on the scaled grid, with sum a unit modulo D. Use at most two active degrees, starting from the complete pair graph in every degree. Put g=(D−1)/2 and t=gm. The sharp number of named degree-pair deletions preserving the old price while attaining an integral solution is
```
2[binom(t,2) + tm + binom(g,2)m²]
= g m ((2g+1)m−1)
= (D−1)k(k−1)/(2D).
```
No such repair is possible at other positive widths. This concerns two active degrees, not two distinct banks whose corrections may aggregate over more degrees.

In any such repair each adjustment vector must be sign-symmetric and have each residue modulo D exactly m times. The first fact comes from the tight fractional matching at the old price. The second follows because the coordinatewise sum of the two vectors is the same unit c modulo D: the two sign symmetries make the multiplicity function invariant under z↦−z and z↦2c−z, hence under a generating translation.

Group positive magnitudes by their unordered residue pair {x,−x} modulo D. Each of the g nonzero groups has exactly m members. Let z be the number of positive magnitudes divisible by D, so there are b=t+z positive entries and k−2b zeros. Necessarily 0≤z≤m/2. Count forced deleted pairs: binom(b,2) negative-negative, b(k−2b) negative-zero, and one negative-positive edge for each unordered pair of unequal positive magnitudes. The latter number is at least binom(g,2)m²+tz, since magnitudes from different residue groups are different. Compared with z=0 this lower bound grows by exactly
```
z(m−1/2)−3z²/2 ≥ z(m/4−1/2) ≥ 0.
```
Thus replacing zeros with multiples of D cannot lower the minimum. This prices each row separately.

For equality use each centered representative of Z/D exactly m times in the first row and, at the same site, the centered representative of c minus that residue in the second. Every magnitude within a group is now the same, so the lower bound on unequal pairs is exact. Delete exactly negative-sum edges; a tight fractional perfect matching pairs each nonzero magnitude to its opposite and gives the m≥2 zeros a matching (for odd m, use one triangle at weight 1/2 and pair the rest). The repair stays positive by the stated margin. For D=3 this gives ten at six sites and forty-four at twelve, while D=5 gives eighteen times two, i.e. thirty-six at ten sites. The optimization is entirely within the comparison LP and does not claim realization by consecutive integers.
