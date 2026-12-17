# Exact generalized Pell cutoff for the below-half blank burst

This extends the [Pell norm-one exception](https://github.com/eliottcassidy2000/math/blob/5165270f138c9917e89d92bbe5e2e753598982bc/research/artin-resonance-grid-pell-below-half-blank-burst.md) in the exact two-bin cosine Stieltjes experiment. Use grid x=(N/j)^2, endpoint j=N, B comparable to N², and Bλ=3+O(B⁻¹). Write the continuous interior maximum x*=1/2+ν/N²+O(N⁻⁴). For the normalization Ω=N, ν=−γ/8 in the [finite-frequency expansion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9f5665d90ee2ecc1e86f63e8361cdb07195576b0/research/artin-stieltjes-finite-frequency-shift-of-blank-threshold.md).

Fix a positive norm d=J²−8N², J odd. Along any unbounded positive solution sequence, the phase is just below per-grid half. Except at d=3−16ν, the integer physical blank count satisfies
```
d<3−16ν:  B/(3√2 N)+O(1) in every optimum;
d>3−16ν:  O(1) in every optimum, and zero in the relaxed optimum.
```
Constants can depend on the fixed norm, bin layout and bounds on B/N². The upper case does not assert exact integer zero.

## Bracket comparison

Eventually J=2 floor(√2 N)+1. Rationalizing gives {√2 N}=1/2−d/(8√2 N)+O_d(N⁻³). Let x_+ and x_- be the adjacent upper and lower x brackets. Expansion of the reciprocal squares gives
```
(x_+ + x_-)/2 = 1/2 + (3−d)/(16N²) + O(N⁻³),
x_+−x_- = 1/(√2 N)+O(N⁻²).
```
The supporting polynomial H tends to x(1−x) in C³, with error O(N⁻²); its third derivative is O(N⁻²). Thus the sign of H(x_-)−H(x_+) is that of 3−d−16ν, with a strict gap of order N⁻³. The lower-wins case uses exactly the norm-one proof: free relaxed blank demand B/(3√2 N)+O(1); away from the brackets the contact deficit is of order N⁻² or larger, and the losing bracket may receive at most O(N) reads. Moving those reads to the winning bracket costs only O(B⁻¹) in the normalized information-vector residual. This preserves the O(1) blank-count error.

## Upper-wins case: dual slack prices individual blanks

Write g(x)=(1,F0(x),F1(x)) with F0→x, F1→x², and virtual blank mass v=1/(1+Bλ)=1/4+O(N⁻²). The free certificate h_f=1−2H/H(x_+) takes values +1 at 0 and 1, and −1 at x_+. Let L be the linear combination of the coordinates of g with zeros at x_+,1 and value 1 at zero. It converges smoothly to (x−1/2)(x−1)/(1/2), so L(x_-) is positive of order 1/N. Set
```
h = h_f − [(h_f(x_-)+1)/L(x_-)] L.
```
The subtracted coefficient is positive of order N⁻². Thus h(0)=1−Θ(N⁻²), h(1)=1, and h(x_±)=−1. Its second derivative is uniformly positive, so h≥−1 at every grid site outside the empty interval (x_-,x_+), and h≤1 by convexity on [0,1].

There is an exact constrained relaxed design with mass v at the virtual blank and remaining mass at x_-,x_+,1. To see positivity explicitly, set m_I=(1−v+v h(0))/2 and m_E=1−v−m_I. This cancels the first coordinate of Mq for the dual vector q defined by h=gᵀq. Cancel the F0 coordinate by choosing the interior blend with average F0 equal to (m_E/m_I)F0(1). This target is 1/2+O(N⁻²), between the two F0 values, and gives interior fractions 1/2+O(N⁻¹). The last coordinate remains positive by the limiting three-point design, hence Mq is a positive multiple of the target b=(0,0,1). The contact inequality then certifies optimality, and strict slack at zero forbids relaxed physical blanks.

For integer designs put Q=bᵀq and C=1−v(1−h(0)²), so qᵀMq≤C, and write β=Q/C. The exact identity is
```
bᵀ M⁻¹ b − Q²/C = β²(C−qᵀMq) + (b−βMq)ᵀ M⁻¹(b−βMq).
```
Rounding the three positive physical quotas inside the exact contact set leaves the first term zero and costs O(B⁻²) in the second (the limit matrix is nonsingular). Each physical blank contributes at least c/[(B+1/λ)N²] to the first term. Since B is comparable to N², every integer optimum has O(1) such blanks. This is stronger than an o(N) mass argument but not an exact zero test.

## Six positive exceptional norms in the unit-bin example

For u=h=1, Ω=N, the cited moment evaluation gives γ=245/9, so the strict cutoff is 517/9. An odd J forces d≡1 mod 8. Below the cutoff, d=33 and 57 fail: they are divisible exactly once by 3, but J²−8N² divisible by 3 forces both J and N divisible by 3. The six remaining norms and positive seeds are
```
d       1     9     17      25      41       49
(J,N) (3,1) (9,3) (23,8) (15,5) (29,10) (43,15)
```
Multiplying J+N√8 by (3+√8)^r preserves d and eventually gives a below-half phase for every seed. Thus these are exactly the positive fixed norms with square-root blank demand in that normalization. This is a discrete scalar calibration result, not a prime-occurrence or Artin estimate.

The [marked path and jets atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md) suggests the key distinction: a nearest-index mark misses the second-order midpoint of the physical sites. In the exact design that midpoint decides whether the competing bracket is a losing near-contact or part of the supporting set.

## Physical-grid normalization and parallel derivations

The numerical six-norm statement above uses Ω=N while holding the bins fixed. For the physical frequency grid Ω=2πN/h the same midpoint comparison instead has cutoff 3+γh²/(2π²). This is the normalization used in the [parallel physical-grid derivation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1b96f12af69b09560bbbab4748b5a1be27e53bcf/research/artin-resonance-grid-half-phase-pell-blank-criterion.md); see also the [parallel strict dichotomy](https://github.com/eliottcassidy2000/math/blob/49ece09be2cf7cd2715056e59a6febf691538b3f/research/artin-resonance-half-phase-pell-blank-dichotomy.md). For u=h=1 the physical cutoff is 3+245/(18π²), strictly between 1 and 9, so norm 1 is the **only positive fixed norm** with a square-root blank burst on that physical grid. The difference between one and six is solely the choice of cutoff scale; it is not a disagreement about the same experiment.
