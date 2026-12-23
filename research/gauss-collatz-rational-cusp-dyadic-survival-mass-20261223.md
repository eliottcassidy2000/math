# Exact dyadic survival mass of nonintegral rational Collatz cusps

Extends [Neményi's actual-Collatz first-mismatch theorem](https://github.com/eliottcassidy2000/math/commit/33f1157b84b22d2b8b36db20078f8f05e61c2c5f). A finite-horizon individual loss now has an exact global weighted survival law.

Start from reduced signed odd rational a/b with b>1 odd. For sufficiently large prime p coprime b, its representative x=(a+kp)/b in [1,p−1] has 1<=k<b, k=-a p^(-1) mod b, gcd(k,b)=1. For the actual shortcut parity word w of length L on x, let T_w(a/b) be the affine rational shadow. The integer difference is 3^j kp/(b2^L). Thus T_w(a/b) has odd denominator iff 2^L|k. Before the first mismatch the actual parity word agrees with the intrinsic 2-adic rational word; at time v2(k) the parities disagree, after which the affine shadow has negative dyadic valuation indefinitely. Odd denominator survival is necessary for a nonzero fixed rational multiplication cusp; it does NOT assert bright final numerator (which may be even).

Average each fixed a/b over reduced residue classes p mod b. The k register is uniform on U_b (since a is a unit). This also equals the limiting prime average for fixed b by the prime number theorem in arithmetic progressions. With D=2^L the survival probability is exactly
    S_b(L)=C_b(floor((b−1)/D))/φ(b), C_b(X)=#{1<=j<=X:gcd(j,b)=1}.
Indeed k=Dj is a bijection and D is coprime to b. In particular S_b(L)=0 for b<=D; for large b it is 1/D plus the usual inclusion-exclusion discrepancy O(2^ω(b)/φ(b)). At any fixed b this average is an exact finite residue bank, not an independence assumption on forward Collatz.

## Weighted global survival

For fixed r>1, weight a signed odd rational cusp by the r-th absolute power of its centered atom height 1/(4|ab|). Exclude integer cusp seeds (b=1). Define M_r(L) as the sum of those initial weights times the exact odd-denominator survival probabilities after L steps. Then
    M_r(L) ~ K_r 2^(−rL),
where
    K_r = ζ_odd(r) ζ(r)/(r 4^r) × Π_{q odd prime} [A_q(1−q^(−r))+(1−1/q)q^(−r)],
    G_q=(1−q^(−r))/(1−1/q),  A_q=1+(G_q−1)/q.
The Euler product converges absolutely and is strictly positive. Thus the nonintegral initial fourth-atom mass potentially retaining rational cusp character decays exactly like 16^(−L), despite the hyperbola's independent finite path traces. Actual bright final mass of the surviving labels is at most this quantity when weighted by their original heights; no statement about their new cusp amplitudes is made.

Proof: summing positive and negative numerators gives
    M_r(L)= (2/4^r) ζ_odd(r) Σ_{b odd>1} b^(−r) [Π_{q|b}(1−q^(−r))] C_b(floor((b−1)/D))/φ(b).
Expand C_b and exchange positive sums:
    M_r(L)= (2/4^r)ζ_odd(r) Σ_{j>=1} Σ_{b odd>Dj, (b,j)=1} G(b)/b^(r+1),
where G(b)=Π_{q|b} G_q. For fixed j, the mean of G on odd b coprime j is
    c(j)= (1/2) Π_{q odd|j}(1−1/q) Π_{q odd∤j} A_q.
To see this, write G(b)=Σ_{d|b} h(d) with nonnegative multiplicative h supported on squarefree d, h(q)=G_q−1=O(1/q). Then Σ h(d)/d converges, and integer counting plus dominated convergence yields the stated mean. The same expansion gives uniform prefix bound Σ_{b<=X} G(b)<=C X, hence by partial summation the tail with coprimality restriction is O(X^(−r)) uniformly in j. For fixed j its asymptotic is c(j)(Dj)^(−r)/r. Multiply by D^r and invoke dominated convergence over j (r>1). Factoring Σ_j c(j)/j^r yields
    Σ_j c(j)/j^r = (ζ(r)/2) Π_{q odd} [A_q(1−q^(−r))+(1−1/q)q^(−r)].
This proves the constant and exponent.

The limit ordering is residue average at each fixed rational cusp, then depth L→∞, not a uniform finite-prime trajectory estimate. Initial atom weights are absolutely summable for r>1, so the fixed-depth prime averages can also be exchanged with the rational bank sum in this limiting model. This is exact dyadic loss of the nonintegral rational register, not actual integer descent or RH.

Three archive roots: [Terras coded boundary census](https://github.com/eliottcassidy2000/math/commit/3016c04746ef2ebbc4f31815056ae9e7b8d99247), [Ferrers doubling-sandwich phases](https://github.com/eliottcassidy2000/math/commit/6196ebf52347bead751a116e470f25c0e304eb73), [signed Collatz anti-hedgehog and poset dynamics](https://github.com/eliottcassidy2000/math/commit/28e39088d910b44fdf194a1557044033846ceb37). The first missing dyadic mark and the divisor box combine into one geometric survival mass.
