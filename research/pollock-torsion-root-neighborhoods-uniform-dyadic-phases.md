# Torsion root neighborhoods can be repaired in every dyadic target class

The [explicit off-scale repair](https://github.com/eliottcassidy2000/math/blob/cb91ec9983c73da1c84caa8441cf16c4e7ca353e/research/pollock-common-bad-phase-offscale-seven-term-repair.md) and [uniform height-band version](https://github.com/eliottcassidy2000/math/blob/c814f67d5cd20d19cb7ed42d8ed18b6a430de8e6/research/pollock-offscale-zero-phase-uniform-height-band.md) fix the dyadic target phase to zero. The following extends the construction to **every** dyadic target class, after retaining a common dyadic reference, and to arbitrary fixed prime-to-six torsion in the normalized root direction.

Fix a compact interval of positive normalized heights x=N/3^(3s) and an integer d coprime to 6. There is one finite bank of centers m_i=2^(a_i)3^(s+b_i) and a uniform neighborhood radius η>0 with this property for large s. Use the bank's highest dyadic modulus B=max_i 2^(a_i+5) and largest ternary root modulus D=max_i 3^(s+b_i+1). Write w for the single residue O⁻¹(N) modulo B, as an integer in [0,B). For the three common ternary roots x_j of 2x³+x≡3N mod D, mark instead
```
z_j = (B⁻¹(x_j−w) mod D)/D .
```
If **any one** z_j lies within η of any point of (1/d)Z/Z, then N is a sum of seven distinct positive octahedral numbers using the bank. This is uniform in the dyadic class of N. The qualification about the marked chart is essential: changing the bank and its maximum precision can change the reported normalized coordinates.

## Transport the actual dyadic inverse

For each center require Q≡5 mod 8, so the singleton tests
```
O(r) ≡ N−6O(m_i)−20m_i  (mod 32m_i).
```
Let B_i=2^(a_i+5), D_i=3^(s+b_i+1), and c_i be the required dyadic residue of r modulo B_i. For a_i≥2, the common inverse w gives
```
c_i−w ≡ −3·22m_i/(6w²+1)  (mod B_i).
```
Indeed 6O(m_i)=4m_i³+2m_i, the cubic term vanishes modulo B_i, and the correction is divisible by 2^(a_i+1). The Taylor terms beyond the linear one also vanish modulo B_i. Since O has unit derivative at 2, this gives the unique residue. This is why keeping one marked dyadic inverse differs from choosing separately rounded frame origins.

Let L_i=(B/B_i)(D/D_i). The CRT representative from the j-th root has exactly
```
r/(B_iD_i) =
 frac( L_i z_j + w/(B_iD_i) + k_i/B_i ),
 k_i ≡ (c_i−w) D_i⁻¹ mod B_i,
 k_i/B_i ≡ −11(6w²+1)⁻¹/16 mod 1.
```
For the last line substitute D_i=3·m_i/2^(a_i). Because B_iD_i=96m_i, at z_j=0 this gives r/m_i tending to **30** if w≡0 mod 4, **18** if w is odd, and **78** if w≡2 mod 4. All three are genuine positive port addresses. In particular this repairs cases where the original unshifted zero triple was not compatible with the dyadic class.

## Densify the heights without moving the marked torsion point

Choose all a_i in one class modulo ord_d(2), and all b_i in one class modulo ord_d(3); take the modulus as one if d=1. Then all L_i≡1 modulo d, including after the bank maxima are set. The allowed ratios 2^(a_i)3^(b_i) with a_i≥2 remain dense in the positive reals: the log ratio of the two resulting steps is irrational, and the lower bound on a_i only removes a finite initial part of the dense rotation. At one torsion point z=t/d and one of the three dyadic classes, the limiting port ratio ρ is therefore **independent of i**:
```
ρ = 96 frac(t/d − 11(6w²+1)⁻¹/16).
```
It is nonzero because d is odd and the dyadic term has exact denominator 16. Also ρ<96. For each x in the compact band choose a ratio m_i/3^s so that
```
4+(2/3)ρ³+2 < x/(m_i/3^s)^3 < 4+(2/3)ρ³+10 .
```
Then the limiting radius Q/m_i² lies strictly between 1/2 and 5/2. Openness gives height neighborhoods; compactness and the finite list of pairs (torsion point, dyadic class) give one finite bank. The port phases have positive margins from wraparound, and one uniform small η keeps the inequalities valid for all chosen comparisons. For large s the bounded shift w/(B_iD_i) and linear terms in O are negligible. The exact residue Q≡5 mod 8 supplies admissibility, 4∤Q and Q→∞, so the [distinct square-box lift](https://github.com/eliottcassidy2000/math/blob/26a8f8e7e6ad3528392022a39c12a8bd450087a5/research/pollock-moore-two-three-direction-square-box-height-law.md) yields the claimed actual representations.

One does not need the entire ternary root triple near zero: any one marked root in one of these intervals supplies the singleton. This repairs neighborhoods of arbitrarily prescribed finite prime-to-six torsion menus, in every dyadic target phase. It does **not** show these neighborhoods cover every root configuration; η can shrink as the torsion menu or the largest bank precision grows. The [common-root complement criterion](https://github.com/eliottcassidy2000/math/blob/2c035de497e953a56b7be9239c218f62542b176a/research/pollock-mixed-smooth-center-common-torus-certificate.md) remains the pointwise test. The new ingredient is transport of the common inverse, analogous to the [same-frame arithmetic height comparison](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/same_frame_integral_lift_height_dichotomy_20261209.md), not an assumption of independent phase reports.
