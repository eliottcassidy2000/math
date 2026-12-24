# Extremal simple edit eigenvalues without deleting exceptional classes

The [Gaussian bulk comparison](https://github.com/eliottcassidy2000/each-problem/commit/e871eaaf9ac9e7c988db5ffa550d92330bd8a329) leaves the extrema open. The [exact weighted edit spectrum](https://github.com/eliottcassidy2000/math/blob/10f14831b966aacfe46248fcd66e9e2772cd2bb9/05-knowledge/results/tournament_dictionary_edit_spectrum_and_hamilton_bridge_20261211.md) gives weighted bottom −M+2 floor(n/2), top M and second M−4, M=binom(n,2). Let A be simple adjacency, B the symmetric weighted edit matrix including loops, u_i=sqrt(orbit size). The following bounds hold in both ordinary and merged quotients for large n:

  −M+floor(n/2) ≤ λ_min(A) ≤ −M+2 floor(n/2)+O(n^(7/2)2^(−n/2)),
  M−O(n^4 2^(−n)) ≤ λ_max(A) ≤ M,
  M−4−o(1) ≤ λ_2(A) ≤ M−2.

The lower bottom and upper second bound use **all classes including the exceptional ones**. The opposite inequalities are one-sided: they do not prove the simple bottom is asymptotic to the weighted bottom at additive o(n) accuracy.

## Positive-form comparison on the complete quotient

For both signs one has the Loewner inequality
  MI±B ≤ 2(MI±A).

Indeed B≥A entrywise (each nonzero off-diagonal B_ij is sqrt(m_ij m_ji)≥1), B u=M u, and u>0. Set f_i=x_i/u_i. The quadratic form MI±B is exactly
  (1/2)Σ_ij B_ij u_i u_j (f_i±f_j)².
The corresponding A form plus residual Σ_i (M−(Au)_i/u_i)x_i² gives MI±A. Every omitted weight B−A contributes a square bounded by 2(f_i²+f_j²), so the omitted form is at most twice this nonnegative residual, even for loops. This proves the comparison. Its ordered eigenvalue consequences give λ_min(A)≥−M+floor(n/2), λ_2(A)≤M−2. The ordinary degree bound gives λ_max(A)≤M. This method uses a Perron-weighted form, not a false assertion that deleting positive adjacency entries gives Loewner order.

## How much of the weighted bottom leaks onto exceptional labels?

Let f be the weighted bottom eigenfunction in labeled spins: full-spin product times Pfaffian of the skew spin matrix for even n, and the augmented Pfaffian with one fixed extra vertex for odd n. Its squared and fourth moments are those of the Pfaffian P. The exact second moment is the number of matching monomials, by Walsh orthogonality. We have
   E P⁴ / (E P²)² ≤ n+1.
To prove this, successively replace independent sign entries by independent real standard Gaussians. Conditional on all other entries, P is linear in the entry being replaced, and its fourth moment increases by twice the fourth power of that coefficient; the second moment is unchanged. For a Gaussian skew matrix of even order 2m, rotate the first-row vector among the remaining vertices to a single coordinate. Its length has independent chi law of degree 2m−1, and the remaining Gaussian skew block is invariant under that rotation and independent of the first row. Pfaffian expansion then gives the product recursion with dimension reduced by two. The normalized Gaussian fourth moment is ∏_(d=1,3,...,2m−1)(1+2/d)=2m+1. In odd order the deterministic extra connection vector has length sqrt(n); rotate it to one axis and expand, reducing to even order n−1. The normalized fourth moment bound is then n. This argument does not require a pointwise upper bound on the enormous Pfaffian matching sum.

The peer's labeled exceptional probability b is O(n²2^(−n)). Normalize f to unit labeled L² norm. Its exceptional squared mass is at most sqrt((n+1)b)=O(n^(3/2)2^(−n/2)) by Cauchy–Schwarz. The isometric orbit-size coordinate turns this into exactly the same squared mass of the symmetric B eigenvector. Delete those coordinates of the vector, not of the claimed full operator. If v is a unit eigenvector of B at λ and z its exceptional projection, the Rayleigh quotient of y=v−z differs from λ by (z^T Bz−λ||z||²)/(1−||z||²), of absolute value ≤2M||z||²/(1−||z||²). For y supported on good coordinates A and B have identical quadratic forms. Testing y against the full A proves the one-sided upper bottom bound.

Similarly the constant labeled top eigenfunction loses only b mass and gives λ_max(A)≥M−O(Mb). The first two weighted modes are constant and normalized wedge sum. The wedge sum has degree two and is a sum of O(n³) distinct sign monomials, hence square sup O(n³) after L² normalization. Every unit combination of these two modes loses O(n³ b) mass on exceptional labels. Project their two-dimensional space onto good coordinates; for all sufficiently large n its dimension stays two. The same Rayleigh estimate with finite-dimensional spectral restriction (or a direct norm comparison costing O(M sqrt(n³b))) gives λ_2(A)≥M−4−o(1) by min-max. The exceptional orthogonal complement could still carry different extremal modes, which is why the full-operator lower estimates are needed.

Archive connections: [signed edit spectrum](https://github.com/eliottcassidy2000/math/blob/10f14831b966aacfe46248fcd66e9e2772cd2bb9/05-knowledge/results/tournament_dictionary_edit_spectrum_and_hamilton_bridge_20261211.md) provides the explicit Pfaffian and wedge carriers; [strong singular back-arc family](https://github.com/eliottcassidy2000/math/blob/aa58417fd820bb060160b65990ac56c7f378084a/research/ramanujan-tournament-transfer-singular-strong-backarc-family.md) cautions that exceptional local rank is not typical spectrum; [physical sign-observer banks](https://github.com/eliottcassidy2000/math/blob/10f14831b966aacfe46248fcd66e9e2772cd2bb9/05-knowledge/results/tournament_dictionary_spectral_arc_sign_observer_banks_20261211.md) retain signed support rather than discarding the hidden orientation. The actual next test is whether localized bad vectors can lower the simple bottom by a linear number of eigenvalue units, not just affect the bulk.
