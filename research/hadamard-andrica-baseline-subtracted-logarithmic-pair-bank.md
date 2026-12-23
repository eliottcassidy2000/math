# Corrected smooth spatial baseline for the Andrica pair gate

The [midpoint two-prime theorem](https://github.com/eliottcassidy2000/math/commit/2f26500ac3f182b9350eb7e6b41ce47f1e9d6b45) gives the exact reduction and error. Its raw small-nonconstant-mode hypothesis is unnecessarily severe: a smooth taper by itself modulates an otherwise uniform positive energy, so its low modes may have size h³ log X. Subtract this deterministic modulation before asking for cancellation.

Retain X,h,rho,W_j,M_j,Q_j from that theorem. Let b(t)>=0 be any explicit baseline on the support of rho, with sup b=B, and put
```
B_j = integral W_j(t)b(t)dt,
R_j = M_j-B_j.
```
For every center z, by positivity and normalization of Fejer on the length-3X circle,
```
integral rho(t/X)b(t) F_K((t-z)/(3X))dt <=3XB.
```
The marked-hole lower bound is unchanged: any Andrica failure in [X,2X] gives a phase z with actual energy integral >=0.94K h³. Hence an exact **baseline-subtracted gate** is
```
3XB + |R_0| + 2 sum_{j=1}^{K-1}(1-j/K)|R_j| <0.94K h³.
```
This is a triangle inequality on a single *coherent* phase, not an arbitrary sum of mismatched local upper bounds.

Two useful choices:

1. **Adaptive constant baseline** b=M0/integral rho(t/X)dt. Then R0=0 exactly, B<=2M0/(3X), since rho=1 on [X,5X/2]. Set K=max(2,ceil(4M0/h³)), provided K<=sqrt X/2. If max_{1<=j<K}|Q_j-B_j|<=h³/5 and midpoint error <=h³/20, the above upper bound is <=K h³/2 + (K-1)h³/4, so no Andrica failure. The scalar M0 may retain its RH-scale log² term; only O(log²X) residual modes matter. No claim of having proved the pair bound.

2. **Expected secondary-term baseline** b(t)=h(log(t/h)+1-gamma-log(2pi)), positive at large X. This is the derivative of the usual refined Selberg-integral main term in the endpoint, and a natural proposed continuous density, not a theorem at this local scale. Set K=max(2,ceil(6XB/h³)). Then 3XB<=K h³/2. If |Q_j-B_j|<=h³/5 for 0<=j<K, midpoint error eventually <=h³/20, so |R_j|<=h³/4 even at j=0. Sum of all Fejer coefficients equals K, yielding upper <=3K h³/4. Since B=O(h log X), K=O(log X). This asks for only logarithmically many signed pair-frequency tests, and includes the zero mode as a secondary-error bound. It implies eventual Andrica. A fully explicit cutoff still needs an effective bound on the arithmetic residual.

The baseline correction relates Neményi's second-moment remainder gate to the June Toeplitz PSD method: do not demand a small total variance; keep the smooth mean and subtract it coherently at each observed phase. It also avoids a spurious taper-generated obstruction.

Archive roots:
- [RH weighted-knot cutoff](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/rh_24_25_weighted_prime_knot_equivalence_20261209.md).
- [May Fejer Kernel Wild Session](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/07-reflections/fejer-kernel-wild-session-2026-05-30.md).
- [A203069 phase-resolved prime-gap pulses](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/research/heraclitus_A203069_phase_resolved_prime_gap_pulses_20261213.md).
- [Neményi's precise secondary-error budget](https://github.com/eliottcassidy2000/math/commit/fd433c7b87621a540a8a67f9b9889306df832299).

This gives an arithmetic target shaped to match the expected secular energy itself, not a heuristic equidistribution of a tapered measure.
