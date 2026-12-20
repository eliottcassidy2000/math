# Signed elliptic apex charts have a quantitative unsigned face distance

Fix a labelled Paley base of prime order p≡3 mod 4. For two rootless monic cubic charts with the same base and the same labelled apex, let s,t be their ±1 apex incidence vectors. Let D={x:s(x)≠t(x)}, d=|D|, and d₊,d₋ be the counts of the two signs of s on D. Write H_s,H_t for their unordered cyclic-triangle hypergraphs.

Two complementary bounds on their face symmetric difference are
```
|H_s Δ H_t| ≥ d(p−2√p−d+1)/2;
|H_s Δ H_t| ≥ d₊d₋ + (d(p−d)−√(p d(p−d)))/2.
```
The first uses the elliptic structure and is effective when only a few incidences change. The second uses the Paley base discrepancy and keeps the information lost by replacing D with just its size.

For an exact expression, count only faces containing the apex. A base pair entirely off D contributes zero. A pair inside D contributes exactly one iff its two s-signs are opposite: changing both signs reverses which of the two comparators can form the directed triangle. For a cross pair v∈D,w∉D, it contributes one iff χ(w−v)=−s(w), independently of the old sign of v.

For the first bound let A_v be the count of all w≠v satisfying this same test. Then A_v=(p−1−C_v)/2, where C_v is the quadratic sum of (x−v)f(x) for the old rootless monic cubic f. The squarefree quartic has two points at infinity, so its Hasse bound gives C_v≤2√p−1. In summing A_v over D, each inner same-sign pair was counted once, and each inner opposite-sign pair was counted either twice or not at all. After removing those inner contributions and adding the actual d₊d₋ faces, the net loss is at most binom(d,2), giving the first inequality.

For the second bound write the cross count as d(p−d)/2 minus half the bilinear form of the Paley skew character matrix between 1_D and s·1_{Dᶜ}. That matrix satisfies QQᵀ=pI−J, by quadratic character orthogonality. Its operator norm is √p, and the two vectors have norms √d and √(p−d), giving the second inequality.

In particular, a single apex-incidence change, if both charts exist, changes at least ceil((p−2√p)/2) unsigned faces; this is a distance statement between marked charts, unlike the [unmarked apex incidence gap](./elliptic-paley-unsigned-cyclic-face-apex-trace-reconstruction.md). It is not a decoding theorem for arbitrary unlabelled hypergraphs, and no global elliptic claim is involved.

## Distinct cubic charts are separated at order p²

For two distinct monic rootless cubics, their product is squarefree of degree six, since each cubic is irreducible. The genus-two Hasse–Weil bound for y²=fg, with its two points at infinity, gives |p−2d|≤4√p+1. Moreover |d₊−d₋|≤2√p by applying the elliptic Hasse bounds to the two cubic sums and subtracting. The exact pair formula and the same operator norm in both directions therefore give

```
|H_s Δ H_t| = 3p²/16 + O(p^(3/2)).
```

Indeed d(p−d)/2 + d₊d₋ = dp/2 − d²/4 − (d₊−d₋)²/4; substitute d=p/2+O(√p). The base is fixed and labelled throughout. Thus different cubic polynomials produce different labelled unsigned-face sets for all sufficiently large p, with a definite fraction of the apex pairs differing. Arbitrary relabeling of the base is a different question.
