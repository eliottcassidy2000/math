# Exact single-prime return costs in nested tournament banks

**Proved.** Let k=2^d−1, d powers of two, and fix an odd prime p with v_p(k)=1 from some level onward. Asymptotically weakly correlated periodic marking signs must disagree with any binary predictor from the pth-power address on at least (δ_p−o(1))k slots. This is sharp for the *actual* power read in nested, doubling-fixed, full-phase Gumbel towers. With a,b the consecutive positive odd integers bracketing √p,
```
δ_p = 1/2 − (p+ab)/(2p(a+b)).
```
Thus the five separate Fermat tests have defects 1/4, 3/10, 13/34, 241/514 and 65281/131074. These are five separate optimal towers, not simultaneous attainability for one tower. The theorem also gives a multi-anchor bank for each fixed p. [Nemenyi independently obtained the four Fermat cases](https://github.com/eliottcassidy2000/math/commit/43144a50449be744b1666593182b4c61376f283d) during this session. The odd-lattice finite envelope and the simultaneous bank are written separately here.

## 1. The fiber envelope

Let M=k/p and use CRT coordinates (x,t)∈Z/M × Z/p. The power address is (px,0). Write S_x=Σ_t b(x,t). The best binary predictor on this fiber disagrees in (p−|S_x|)/2 slots, irrespective of how the fiber's address is named. If C(r) is the unnormalized periodic correlation, summing over the kernel shifts gives
```
Σ_x S_x² = k + Σ_(j=1)^(p−1) C(jM).
```
No factor of p is missing: for each fiber, the p directed cyclic matchings partition its ordered pairs. The absolute sum lies on the positive odd lattice. Since (|S|−a)(|S|−b)≥0 there, |S|≤(S²+ab)/(a+b). This proves the finite lower bound
```
min error fraction ≥ δ_p − [Σ_(j=1)^(p−1) C(jM)]/[2k(a+b)].
```
Equality in the envelope occurs exactly when all fiber sums have magnitude a or b. This is a signed bit statistic, not a bare cardinality/rank read of the p-fiber. The previous [cubing result](https://github.com/eliottcassidy2000/math/commit/bb62f439a372c3b19dbe1f358d9ad96090abe251) appears because the two magnitudes 1 and 3 are the only possibilities.

## 2. Match the majority to the actual return

For p=3 use the preceding majority construction. Let p≥5. As before, assign a fair seed sign z_x per doubling orbit in Z/M. On a full orbit choose representative x and pin slot zero to s=z_x. Prescribe S_x=mA, where m=z_(px) and A is a or b with independent probabilities making E A²=p; in particular Pr(A=b)=(p−a²)/(b²−a²). Fill the nonzero slots uniformly among all words with the chosen sum and pinned sign. This is always possible since b≤p−2. Transport the whole fiber by (x,t)↦(2x,2t). A full orbit has length d, and 2^d≡1 mod p, so the transport closes. Short orbits may use the constant z_x. The literal pth-power read is z_(px), the majority on every full orbit.

Each nonzero kernel shift has expected raw autocorrelation zero within a full fiber: the other p−1 labels are exchangeable, and each nonzero shift has two ordered pairs using slot zero and p−2 not using it. The expectation is therefore the same at every nonzero shift, and their total expectation is E(S_x²−p)=0. Exchangeability persists at every transported fiber because multiplication by 2 permutes the nonzero slots. This argument does not require s and m to be independent for p≥5.

At a nonzero base shift u, centered labels at x and x+u are independent whenever their orbit seeds are disjoint. The exceptional x solve congruences derived from px, x and p(x+u), x+u and powers of 2. Just as for p=3, the gcd bound is O_p(2^(d/2)) per congruence: for j≤d/2 use the size of p·2^j−1 or 2^j−p, and for j>d/2 multiply by the unit 2^(d−j). The coefficients 2^j−1 have the same bound, and if zero the nonzero u makes the congruence inconsistent. There are O_p(d√k) exceptional slots. Short orbits also occupy O_p(√k) slots. Each seed affects O_p(d) slots, and each power address has p preimages. Bounded differences and a union bound therefore give maximum normalized off-shift covariance O_p(d√(log k/k)) and actual defect δ_p+o(1).

At each step preserve the earlier labels on the embedded subfield by overwriting O(√k) slots; both statistics change by O_p(√k) before normalization. This preserves the doubling symmetry and the literal induced-subtournament embedding of the earlier work. All four p≥5 in the classical list are s²+1 for s=2,4,16,256, so a=s−1, b=s+1, the two magnitudes are equally likely, and the expected absolute sum is s. Their valuation is exactly one: p occurs once in 2^(2^(i+1))−1=(p−2)p and later quadratic factors are 2 mod p. Exact local checks verified the pinned fill and the moments in all eight sign/magnitude cases at each of the four sizes.

## 3. A bank reaching the same costs

For each new level take K independent unpatched anchors, all using the same fixed p. A pair of different anchors has centered, independent labels before patching, so its cross-correlation has expectation zero at *every* shift. Change one seed and it again moves O_p(d) terms. Union over all K²k shifts and K defects gives normalized covariance O_p(d√(log(Kk)/k)), and the same-sized defect deviations, with positive probability. Different anchors are then in different completion classes, since otherwise some absolute correlation would be k. Assign any earlier parent to each anchor and overwrite its old subfield; the extra O_p(k^−1/2) correlation error is uniform and the child contains that parent. Making at least one child of each earlier root yields a bank of nested towers.

For one shared uniform target, use the k phase correlations for each anchor and both signs of each correlation. The bounded-input [rectangle CLT](https://arxiv.org/abs/1412.3661) applies to 2Kk coordinates if log^7(2Kk)=o(k). The Gaussian comparison in the earlier proof tends to zero if the maximal covariance error times log²(2Kk) goes to zero. Both conditions hold for K≤exp(k^η), fixed η<1/7. Thus the joint distances are uniformly approximated by independent *finite-k* Gaussian phase maxima, with possibly different thresholds across anchors. This does not take products of unquantified extreme-value asymptotics. It complements the [prime-address bank](https://github.com/eliottcassidy2000/math/commit/8a2a684892358813d1deb4bd709f56bdb3532d79), by preserving marked p-return optimality, doubling invariance and nested parents, but is existence by orbit sampling, not its explicit polynomial construction.

**Scope.** Each p is fixed before the clock grows, with constants allowed to depend on p. The binary marks live in the gauged chart; power maps are not asserted to be automorphisms of a physical tournament. This finite result does not construct an absolute shtuka. A simultaneous two-prime construction would have to satisfy row and column majority constraints on one CRT grid; the single-prime envelope does not prove that both can be saturated.
