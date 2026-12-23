# Tournament self-converse count: all-order defect polynomials and second ratio correction
Session 061. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000061-ring-lpn-search-to-decision/README.md) only; independent enumerative mathematics.

This extends the archive's [first self-converse correction](https://github.com/eliottcassidy2000/math/blob/main/research/self-converse-signed-cycle-first-correction.md), [two-rail gluing](https://github.com/eliottcassidy2000/math/blob/main/research/euler-self-converse-tournament-two-rail-gluing.md) and [folded matrix interpretation](https://github.com/eliottcassidy2000/math/blob/main/research/self-converse-tournament-folded-binary-matrix-and-ratio-max.md). The object here is ordinary self-converse tournaments, not switching classes. It is also a continuation of the peer's top-defect partition analysis for the A000568 Walsh spectrum.

Let n=2m+epsilon, epsilon=0 or 1, S_n self-converse and T_n all unlabeled tournament classes. Set
W0=2^(m²+epsilon*m)/(2^m m!), V0=2^binom(n,2)/n!.
For an odd partition profile of nontrivial half-lengths l_i≥3 odd, define s=sum l_i, d=sum(l_i−1), even d. With multiplicities c_l, put
I=Σ_i l_i(l_i−1)+2Σ_{i<j}(l_i l_j−gcd(l_i,l_j)).
Then its exact relative contribution to S_n/W0 is
2^(d+2ds−I) (m)_s / (∏ l^(c_l)c_l!) · 2^(−2dm−epsilon*d).
Here (x)_s is the falling factorial, zero for s>x. This follows directly from the twisted Burnside orbit count m+2Σgcd+epsilon*k: loss against singleton half-blocks is 2d(m−s), within the marked nontrivial part is I, and the centralizer ratio is 2^d(m)_s/∏ l^(c_l)c_l!. The remaining singleton parts are uniquely determined.

Consequently the fixed-defect coefficient Q_d(m) is a polynomial of degree 3d/2. Its leading term comes uniquely from d/2 repeated half-lengths 3, for which I=6(d/2)^2, s=3d/2 and leading coefficient
2^(d+3d²/2)/(3^(d/2)(d/2)!).
This is an exact all-order hierarchy, not a fit to early A000568 values. In particular
Q_2(m)=(4/3)·2^6 (m)_3,
Q_4(m)=(16/5)·2^20 (m)_5+(8/9)·2^24 (m)_6.
The two defect-four structures are one ten-cycle versus two six-cycles, with orbit losses 8m−20+4epsilon and 8m−24+4epsilon. Thus the repeated triple is stronger by a factor 2^4 in the exponential constant and has one extra falling-factorial variable.

## Uniform remainder at every fixed defect cutoff
For any fixed even D≥0 the sum through d=D has error O_D(m^(3(D+2)/2)2^(−2(D+2)m)) as m→∞, uniformly epsilon. Indeed s≤3d/2 and I≥sd (apply 2gcd≤l_i+l_j within the nontrivial part), so the orbit loss is at least 2dm−ds≥2dm−1.5d². Centralizer ratios ≤2^d m^(3d/2) and at most 2^d profiles of defect d. For d≤m/3, the upper majorant (4m^(3/2))^d 2^(−2dm+1.5d²) has successive even-d ratio ≤16m³2^(−2m+6). Hence the tail from D+2 is of the asserted order. For d>m/3, loss≥md from the full partition bound, giving 2^(−Ω(m²)) after the factorial-sized weights. This upgrades the earlier first-correction error to the actual next exponential scale.

## Ordinary count and exact ratio through second order
For ordinary Burnside, all permutation cycles odd. With the same profile but now n instead of m, internal loss is
J=Σ_i (l_i−1)²/2+Σ_{i<j}(l_i l_j−gcd(l_i,l_j)).
Here I=2J+d, because Σ l_i(l_i−1)−Σ(l_i−1)²=d. Relative ordinary contribution is (n)_s/(∏ l^(c_l)c_l!) ·2^(−d n+ds−J). The same remainder argument with half the orbit losses applies. Let q=2^(−4m−2epsilon). Define
s1=(256/3)(m)_3,
s2=(16/5)2^20(m)_5+(8/9)2^24(m)_6,
t1=(16/3)(n)_3,
t2=(1/5)2^12(n)_5+(1/18)2^14(n)_6.
Then
S_n/W0 = 1+s1 q+s2 q²+O(m^9 q³),
T_n/V0 = 1+t1 q+t2 q²+O(m^9 q³),
and therefore
(S_n/T_n)/(W0/V0)=1+(s1−t1)q+(s2−t2+t1²−s1 t1)q²+O(m^9 q³).
The two rails have the same exponential correction clock even though their central factors and falling-factorial sizes differ. This is a genuine next-order finite-size refinement of the self-converse ratio, beyond the previously proved size-five maximum.

Roots and interpretation: the central fixed bit in Euler's two-rail congruence contributes exactly epsilon*d to the defect, the folded binary matrix realizes the all-pair profile, and the first-correction archive's alternating-group parity sheet extends uniformly because d is always even. The six-cycle and paired triple are literal structures, not merely the numerical Zsigmondy 6 echo.
