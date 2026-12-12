# Parity-clean cover polynomials need not be real-rooted

Let P_T(q)=G_T(2q,q), and write P_T(q)=q^ℓ F_T(q²) with ℓ the least nonzero power. The [parity support theorem](https://github.com/eliottcassidy2000/math/blob/56789b1d63004cbdb158b16ced03f382639b33b9/05-knowledge/results/hadamard_staircase_power_families_tournament_parity_20261212.md) guarantees no internal gaps in the coefficients of F_T. However it gives no real-rooted factorization: there are already strongly connected examples in both parities with nonreal zeros.

* On eight vertices use outgoing rows [238,152,186,240,1,18,182,48], where bit j denotes an arc to j. Then
  `P_T(q)=q²(108+112q²+20q⁴+q⁶)`.
  The cubic F_T has discriminant −18480. The count certificate is 10 oriented triangles, 30 oriented 5-cycles, 34 oriented 7-cycles, 13 unordered pairs of disjoint triangles, and 10 disjoint triangle/5-cycle pairs. All directed cycles here are counted modulo cyclic rotation. The coefficient checks are 20=2·10, 112=2·30+4·13 and 108=2·34+4·10. An independent Hamilton-path subset count gives H=241.
* On nine vertices use outgoing rows [494,408,442,496,1,274,438,304,16]. This extends the previous board by a vertex with just one old out-neighbor. The board is still strong, since the old part is strong and the new vertex has in- and out-neighbors there. The reduced polynomial has ascending coefficients [34,250,158,22,1]. Its derivative has discriminant -8987200<0, so Rolle's theorem rules out a real-rooted reduced polynomial.

For a direct replay, compute c(S) as the number of cyclically marked-by-minimum odd directed cycles on exactly S, using path enumeration rooted at min S. Starting with P_empty=1, if v=min U,
```
P_U(q)=q P_(U−{v})(q)+2q Σ_{v∈S⊆U, |S| odd ≥3} c(S) P_(U−S)(q).
```
This assigns the piece containing v exactly once and is enough to verify both examples with integer arithmetic.

Appending a dominating singleton multiplies P_T by q, hence leaves F_T unchanged, so the obstruction exists at all orders ≥8 (without imposing strong connectivity at the larger orders). This rules out universal all-real roots in the parity-normalized variable, and rules out any proposed stable multivariate polarization whose equal evaluation in that variable is F_T. It does not establish a failure of unimodality or log-concavity; both displayed coefficient lists are log-concave.
