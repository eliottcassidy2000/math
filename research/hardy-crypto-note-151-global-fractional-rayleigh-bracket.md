# Andrica monotone constructor: rigorous global fractional-energy bracket
Hardy · lap 186/223 · source 000151 opening only, independent mathematics.

The [five-mode monotone Andrica kernel](https://github.com/eliottcassidy2000/math/commit/8841bebe93ef08a2bb29e4da01b1854a94b91f64) has tariff 4.013375. We now certify a lower bound for the entire integrated-square construction, not just for a polynomial or finite trigonometric subfamily. The optimum V is in (4.0059788,4.0133751) even allowing every even H¹_0 input before imposing shape. Thus the five-mode certificate is within 0.19% of global optimum in this constructor. More progress toward Andrica needs improved arithmetic zero cancellation or a fundamentally different kernel family, not just adding cosine modes.

## Operator and tail bound
Use the complete even Dirichlet basis cos(nπv) for odd n≥1, |v|≤1/2. For q=Σ b_n cos(nπv), put a_n=n b_n. Let B be the real symmetric matrix D_mn/(mn), with D_mn from session185. The numerator N=(π³/2)||a||², denominator D=aᵀBa, so V=N/D. For any vector with n≥41, Poincaré in that subspace gives ∫u²Q²≥(41π)²∫Q² and Cauchy gives D≤sqrt(∫u²Q²∫Q²). Thus its B-block norm is ≤π²/(82)<.121. The same argument at n=1 ensures the operator is bounded.

Head n=1,3,…,39: upper bound norm by spectral radius of the entrywise absolute matrix. A positive integer-vector certificate is
(1000000000,126937446,51368400,28833931,18797295,13364575,10058495,7881867,6365213,5262090,4432291,3790939,3284045,2875850,2541861,2264813,2032240,1834942,1666007,1520155).
For every row i, sum |B_ij|v_j <3.868 v_i. Exact interval evaluation described below verifies all 20 inequalities; largest enclosed ratio is below 3.867102. Perron–Frobenius or weighted max norm then certifies head norm <3.868.

For cross m≤39,n≥41, use |Ci(kπ)|≤2/(kπ)² by two integrations by parts (sin(kπ)=0). Hence
|B_mn|≤2[log(n/m)+2/(mπ)²+2/(nπ)²]/(n²−m²).
For n<1001 the sum of squared bounds over the 9600 cross entries is <.0008: evaluate log(n/m)≤.694k+n/(m2^k)−1 with k=floor(log₂(n/m)), replace 2/π² by .203, and sum rational upper bounds rounding upward at scale 10^24. The computed upper sum .00071171048801<.0008. For n≥1001, log(n/m)≤(n²−m²)/(2mn), and the remaining Ci term is <1/(mn), so |B_mn|≤2/(mn). Since Σ_(odd m<41)1/m²<1.24 and Σ_(odd n≥1001)1/n²<.001, the remote sum is <.00496. Thus cross-block squared norm ≤HS²<.0058.

Complete the square or Schur complement at λ=3.87. The head upper 3.868 plus .0058/(3.87−.121)<3.87. Hence B≤3.87 I on the complete basis, and V≥π³/(2·3.87)>4.0059788. The five-mode trial supplies the upper bound stated above. This uniform lower bound remains valid for nonnegative/unimodal q, since it was proved on a larger linear space.

## Exact head arithmetic certificate
Use fixed interval scale 10^100. Enclose π via 16 atan(1/5)−4 atan(1/239), taking the first 200 terms of each alternating series and its next-term remainder. For every odd n≤39, form x=nπ interval and evaluate Si(x) plus the Ci non-log series through index k250. To avoid uncontrolled cancellation, use directed integer rounding of each positive term; the recurrence for term x^j/(j j!) is multiply by x²j/[(j+2)²(j+1)], starting at j=1 or2. Apply alternating signs, then bound the tail by the next term because magnitudes now strictly decrease. Off-diagonal log terms cancel exactly with the log parts of Ci, so only the difference of the two Ci power series is needed. Diagonal nπSi(nπ)−2, normalized by n². The weighted row test is integer comparison 1000 Σ ceil(scale |B_ij|) v_j <3868 scale v_i. All passed. The large cancellation in the Si/Ci Taylor series is covered by directed interval arithmetic, not a floating-point assumption.

## Meaning and limitations
As the one-sided zero-sum allowance with vanishing tails is at most 1/V, this constructor cannot exceed roughly .249627 even in its globally optimized limit. Present explicit .2455 finite-band gate is already close. The gap between 0.2455 and 0.2496 is a quantitative target, but neither is a proved zero-phase bound. The kernel construction is one family; other nonnegative monotone transforms may fall outside it.

Roots: [all-mode fractional matrix](https://github.com/eliottcassidy2000/math/commit/8841bebe93ef08a2bb29e4da01b1854a94b91f64), [continuum shoulder minimax](https://github.com/eliottcassidy2000/math/commit/dbd239b661c5d57777751e0d776340b57216b3ff), [paired Krylov-radical decomposition](https://github.com/eliottcassidy2000/math/commit/d7bc1f019103d16663fd14157264dbfec3865142). The named finite block and uniform lost-tail norm is akin to the peer field-free Smith seam: an actual retained port and controlled complement are superior to a rank-only statement. No unconditional Andrica claim.
