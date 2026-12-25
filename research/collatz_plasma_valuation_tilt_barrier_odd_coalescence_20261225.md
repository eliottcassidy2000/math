# Odd two-step coalescence is an exact barrier to valuation-only tilting

The [weighted precision-distance theorem](https://github.com/eliottcassidy2000/math/commit/3d6fea35938eba9784c70b68f808566c04bb462a) shows why a constrained overlap moment can be used in the Plasma projection proof. This note closes the most tempting first implementation negatively: on flat profiles penalizing only the valuation of the initial residue difference **cannot improve the asymptotic local twelfth-moment exponent**. The obstruction is a genuinely odd difference with immediate coalescence of parity cylinders.

Write Γ_B(h;z)=sum_{y mod2^B} z^(J_B(y)+J_B(y+h)), A_B=sum_h Γ_B(h)^j, and A_B^odd restricted to odd h. Put g=1+z². All quantities below are for z>0 and integer j≥1.

## Exact odd-lane lower bound

For B≥2 choose h=3^(-1) mod2^B. On the class y≡2 mod4 the two first parity words are 01 and 10 (since h≡3 mod4). Their two-step affine maps coincide modulo 2^(B−2):
    T²(y)=(3y+2)/4,
    T²(y+h)=(3y+3h+1)/4.
Their difference is (3h−1)/4, divisible by 2^(B−2). On y≡2 mod4 the first image runs bijectively through residues modulo 2^(B−2). Their suffix parities therefore agree exactly. This single class contributes
    Γ_B(h;z) ≥ z² g^(B−2).
Hence A_B^odd ≥ z^(2j) g^(j(B−2)). This is not a same-start diagonal: its named difference h is odd.

## Decomposition by shared low-bit depth

For 0≤ν<B and h=2^ν u with u odd, the initial ν parity words coincide. Partition by the common word w of length ν. Its affine multiplier in the suffix transforms the difference to 3^|w| u. The first image on that word cylinder is a bijection modulo 2^(B−ν). Therefore
    Γ_B(2^ν u;z) = sum_{w∈{0,1}^ν} z^(2|w|) Γ_(B−ν)(3^|w| u;z).
Taking the ℓ^j norm over odd u and using Minkowski plus the fact that 3^|w| permutes odd classes gives
    sum_(v2(h)=ν) Γ_B(h;z)^j ≤ g^(jν) A_(B−ν)^odd.
At h=0 the contribution is exactly g^(jB). Thus
    A_B^odd ≤ A_B ≤ g^(jB) + sum_{ν=0}^{B−1} g^(jν) A_(B−ν)^odd.
Let L_odd=limsup_B B^(-1)log_2 A_B^odd. The odd coalescence lower bound gives L_odd≥j log_2 g. The displayed convolution then yields limsup_B B^(-1)log_2 A_B=L_odd: for each η>0 the terms are uniformly O(2^((L_odd+η)B)) and there are B+1 terms. Let η↓0.

Consequently for **every** nonnegative initial-depth penalty (even varying with B) that does not penalize the odd h lane, in particular
    A_B(η)=sum_h 2^(−jη min(B,v2(h))) Γ_B(h)^j, η≥0,
one has exactly
    limsup_B B^(-1) log_2 A_B(η) = limsup_B B^(-1) log_2 A_B.
The lower bound is the unpenalized odd lane; the upper bound is the entire original moment. Thus the precision inequality's positive global prefactor would not buy an improved flat exponent through this valuation-only penalty.

## Numerical control and the actual missing register

FFT autocorrelation at z=41/25,j=12 gives A_B/g^(jB) and A_B^odd/g^(jB):
B=8: 3.0456632, .2781141;
B=12: 4.1244029, .2914314;
B=16: 5.2342318, .3023913;
B=18: 5.8010074, .3075733;
B=20: 6.3759460, .3126962.
These are illustrative floating-point values; the exponent barrier is exact and needs no FFT or asymptotic conjecture.

A revised penalty must mark common *future parity suffixes*, not just shared initial residue bits. The 01/10 collision is already an exact two-step **relative** meet on the residue torus, but the two positive starting integers need not literally meet: their difference can include any multiple of 2^B. One must carry the actual affine increment, integer carry, or downstream observed precision if the goal is physical descent.

This relates the [dyadic valuation distance](https://github.com/eliottcassidy2000/math/commit/3d6fea35938eba9784c70b68f808566c04bb462a), [near-minimum additive energy](https://github.com/eliottcassidy2000/math/commit/50d80454cb2d7c76a74b7704d7f637ad17942af2), [relative highway Fourier graph](https://github.com/eliottcassidy2000/math/commit/ab9b061e903d847a24d3eb38e3284c4d12dc4585), and the [source overlap moment and exact recursion](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex). It is a negative result about a particular refinement, not about all joint symbol-difference tilts and not a Collatz proof.
