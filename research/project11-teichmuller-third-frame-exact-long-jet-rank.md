# The third Project 11 frame: carry rows separate at an exact long-jet spectrum

The [exact head contraction](https://github.com/eliottcassidy2000/math/blob/db8560222d6f5dca5b41403cfa28b8cbc5c5d0f7/research/project11_exact_head_contraction_three_principal_factors_20261215.md) fixes the common head factor, and the [short logarithmic shear chart](https://github.com/eliottcassidy2000/math/blob/bd4dbbf40a9323392b7af804315ce789a1ec0221/research/project11_short_shear_logarithmic_pade_rank_and_scale_jet_20261215.md) prices cancellation below the first carry threshold. The following extends the source's third frame *at its Teichmüller specialization* past that threshold. It detects exactly when the different higher coordinate slots need distinct named rows.

In the [source substitution M57832](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M57832.lean#L19-L23), the third frame sends the two words to (U^e V−A,A). Restrict the three variables to Teichmüller lines and scale the unit head of A to 1. In the zero-increment part of [M01690](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M01690.lean#L13-L24), the first word is then [z]−[1], with z=U₀^e V₀. Before specializing the unit head A₀, the normalized coordinate is the same function at z=U₀^eV₀/A₀, multiplied by A₀^(p^i) on level i. We compute in this normalized formal variable, not on a small set of field points.

## Exact distinct rows below degree p²

For p≥5 let C_i(z) be the universal integral Witt coordinates of [z]−[1], so C₀=z−1 and C_i(0)=0 for i>0. All reductions below are mod p. Set D_i=C_(i+1)−C_i. Then:
```
row                     first nonzero order               coefficient
C_1                     1                                 −1
D_1                     p+1                               −1/2
D_i, 2≤i≤p              2p+1+(i−2)(p−1)                  (−1)^(i−2)/24
D_i, i>p                zero modulo z^(p²)                 —
```
Thus for m retained higher slots, the rank of the raw normalized C_1,…,C_m modulo z^N, N≤p², is exactly the number of entries in this order list strictly below N, using D_i only for i<m. Distinct first orders give pivots directly. In particular *all* higher slots have the same first p−1 coefficients, but after the explicit thresholds there are up to p+1 independent rows. Forgetting the named digit once it agrees with the first logarithmic jet is not an exact compression of the long chart. In the U₀-coordinate the first orders are multiplied by e, when V₀ is a unit on this chart.

## Proof

The ghost equations give
```
Σ_(i=0)^n p^i C_i(z)^(p^(n−i)) = z^(p^n)−1.
B_n(z) = [z^(p^n)−1−(z−1)^(p^n)] / p^n.
C_n(z) = B_n(z) − C_(n−1)(z)^p/p    modulo z^(p²), n≥2.
```
The congruence in the last line is in the rational series ring: all contributions from earlier positive levels have order ≥p². It is not a claim that B_n alone is integral. C_i(0)=0 for i>0 because −[1]=[−1] at odd p. For 1≤j<p the binomial formula gives [z^j]C_n≡−1/j for every n; in particular the coefficient of z is −1. At j=p the C_1 coefficient vanishes. For n≥2 the coefficient is (1−binom(p^n−1,p−1))/p, which is 0 mod p since each factor 1−p^n/l with l<p is 1 mod p². For j=p+1, the raw B_2 coefficient is −1 mod p. The coefficient of C_1^p/p there is −1/2 (one quadratic term in p linear factors); subtracting gives −1/2. This proves the D_1 row.

For D_2, compare B_3−B_2. At indices <2p it is zero modulo p: at nonmultiples of p use the same binomial formula, and at p use the product congruence just given. At index 2p it is −1/2 modulo p, since in the product for binom(p^n−1,2p−1) only l=p contributes to the correction mod p² when n=2; for n=3 none does. The first coefficient of (C_2^p−C_1^p)/p is −1/2 at degree 2p, so the two terms cancel. At index 2p+1 the raw B difference is 0. We have [z^(p+2)]C_2=−7/24 modulo p: the raw coefficient is −1/2 and the two contributions from C_1^p/p are −1/3 and +1/8. The divided-power difference at degree 2p+1 is therefore −7/24+(−1/2)(−1/2)=−1/24, giving D_2 coefficient +1/24.

For n≥3 the coefficients of B_(n+1)−B_n below degree p² are zero modulo p. For nonmultiples this is direct; for a multiple of p, the binomial product has every factor 1−p^n/l equal to 1 mod p² since l<p². This pays the one p lost in division. If E=C_n−C_(n−1) has first coefficient α at order d>1 modulo p, then (C_n^p−C_(n−1)^p)/p starts at order d+p−1 with coefficient α there, in the range <p². To see this, terms of E divisible by p can first be removed: adding p times anything to a p-th power makes a difference divisible by p². Then in the binomial expansion one factor E supplies the first coefficient, since the linear coefficient of C_(n−1) raised to p−1 is 1. Terms with two or more factors of E start higher; the potentially nonintegral E^p/p starts higher too. If d+p−1 reaches p² the difference is zero in the whole truncated range. Thus D_n advances by p−1 and changes sign from D_(n−1), until the last row below p². The largest admitted index is i=p, whose order is p²−p+3; thereafter the truncated differences vanish. This proves the spectrum.

Divided expressions in the proof are used only in ranges where the indicated coefficients have already been shown to be p-integral, or are explicitly cancelled before reducing. Integer ghost replay checked 456 low-jet entries and 44 larger adjacent-level spectra at small odd primes.

## What transfers

This gives an integral dictionary for the low logarithmic rows and a concrete prime-dependent obstruction to retaining *only* that dictionary in the original full chart. It does not identify the whole certificate kernel or prove how products of these rails interact at the original caps. It also does not contradict the head-only contraction: here the functions that separate are the **higher input slots** restricted to the third-shear curve, not additional conditions on a head-only input. A bounded common matrix for the actual joint certificate would have to retain or deliberately quotient these marked higher directions.
