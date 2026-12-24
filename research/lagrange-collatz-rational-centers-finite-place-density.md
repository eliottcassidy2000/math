# Positive rational Collatz centers meet arbitrary finite-place windows

This extends [the simultaneous real/dyadic/ternary construction](https://github.com/eliottcassidy2000/math/commit/e43ff68cbe1f94187943c3a884d98950e4ec6228). In addition to those three windows, one may prescribe **arbitrary finitely many p-adic balls at primes p>=5**, including balls consisting of nonintegral p-adic numbers. The same primitive positive rational cycle meets all prescribed windows. No restrictions are imposed at unselected primes, so this is a finite-coordinate topology statement, not density in a restricted product that requires integrality at every unselected prime. No integer cycles are constructed.

## Same-cost translation packet

Write U_a(x)=(3x+1)/2^a for a prescribed odd-to-odd valuation a. For a modulus Q coprime to 6, look at U_2 U_1 and U_1 U_2 (composition written right-to-left). Their slope is u=9/8, and the offsets differ by 1/4 up to sign. This difference is a unit modulo Q. Choose t the order of u in the finite unit group, and pad the two choices by the same t−1 copies of the first map, placed after the changed block. Both new words now have slope 1 mod Q, identical length and total valuation cost, and offsets differing by a unit. Use Q−1 packets choosing exactly j packets of the second kind for j=0,...,Q−1. The resulting positive words all have the same length and cost, and their translations range over **all** residues modulo Q. In particular choose the translation without changing the two integer indices used to tune the real center.

No group-search assumption about the actual Collatz orbit is used: these are affine valuation words modulo Q. The fixed-point step below makes the chosen word literal over the rationals.

## Prescribing p-adic balls, including negative valuations

For each selected p>=5 prescribe x in r_p+p^(K_p)Z_p, with K_p>=1 (increase the precision if desired). Put d_p=max(0,−v_p(r_p)), with d_p=0 when r_p=0. Choose a single positive J such that 2^J≡1 mod p^(d_p) for each selected p; this is possible by finiteness, with p^0 vacuous. Set s_*=2^J and v_p^*=v_p(1−s_*), a finite integer >=d_p. Take
```
     Q = prod_p p^(v_p^*+K_p+d_p).
```
We will impose on the full cycle word the affine congruences
```
    λ ≡ s_* (mod Q),      β ≡ (1−s_*) r_p (mod p^(v_p^*+K_p+d_p)),
```
where the word acts by x↦λx+β. The offset targets are integral because v_p^*>=d_p and can be combined by CRT. For the fixed point x=β/(1−λ), the denominator factor 1−λ has exact p-valuation v_p^*. Also β−(1−λ)r_p has valuation at least v_p^*+K_p: in multiplying the slope error by r_p we may lose d_p places, which is why the modulus retains that buffer. Dividing gives precisely x−r_p∈p^(K_p)Z_p. For integral target residues a simpler variant uses s_*=2 and v_p^*=0, so D is coprime to every selected prime.

## Put the translation inside the three-place construction

Keep the dyadic prefix w and ternary suffix s from the three-place proof, and insert one translation word F between w and the long run of ones. So the full word is
```
                 w   F   1^m   A   s .
```
Let l0 and S0 be the total odd length and valuation cost of wF, independent of which F is chosen. Let k,R be those of s. The full length is n=l0+m+1+k and total cost T=S0+m+A+R. Choose a common L divisible by the order of the affine map U_1 modulo Q and the orders of 2 and 3 modulo Q. Restrict m to one residue mod L such that n≡0 modulo the order of 3, and restrict A to one residue mod L such that T≡−J modulo the order of 2. Consequently λ=3^n/2^T≡s_*. Also all maps except F are fixed modulo Q along the selected congruence classes. The full offset depends on the translation of F with a unit coefficient (all intervening slopes are units modulo Q). Thus exactly one translation matches the prescribed CRT offset. Choose that F once and keep it fixed.

With wF now a fixed extended prefix, the three-place formula for the real center is still valid with its associated C and the same small d from s. Only the admissible m and A were restricted. For the real interval, choose a fixed open cell subinterval of acceptable η=T−n log₂3 as before, writing T=ceil(n log₂3)+j. We must nevertheless have T≡T0 modulo L, where T0 is now fully determined by the fixed congruences of m and A. Along m=m0+Lh the values n log₂3 mod L form a dense irrational rotation; the required value of ceil(n log₂3) mod L and any open subinterval of its complementary fractional part select a nonempty open interval on this circle. Thus an appropriately large m exists, giving the real center strictly inside its chosen interval and a unique largest valuation A. The cyclic carry argument then gives a literal primitive rational orbit. The original w is still the initial dyadic prefix and s still controls the same center modulo 3^k.

For fixed additional p-adic windows and a fixed real interval, the period length and denominator bit length remain O(K+k+1) in the dyadic and ternary precisions: the auxiliary packet length, the congruence bank L and the uniform fixed-interval rotation mesh are constants depending on the extra windows. This is not a uniform linear cost in the logarithm of arbitrary auxiliary moduli.

## Small literal nonintegral control

The primitive valuation word (2,1,1,1,2,3,7,3) has fixed point 144503/1042015, in (1/10,10). It is 1 mod 8, 2 mod 9, and lies in 1/5+5 Z_5. Indeed the denominator has 5-valuation 1 and 5·144503−1042015=−319500 is a multiple of 125. The letter 7 occurs once. The cyclic carry recurrence verifies exact valuations. This witness comes from a separate small-word enumeration, not a bound for the general compiler.

## Reading and crosswalks

- [Fano remainder capacity](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_binary_line_packing_fano_capacity_20261211.md): a named budget can be insufficient even if a scalar floor looks right. Our packet count is sufficient because the two alternatives differ by a unit at unchanged size and cost, not merely because there are Q choices.
- [The 20q aliquot filter](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/aliquot_20q_balanced_log_zeta_20261209.md): distinct arithmetic observers preserve different lane labels. Here the selected prime windows are forced at the actual rational fixed point, not just at the level of a modular endpoint.
- [Temporal Fourier and equal clocks](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_temporal_fourier_and_equal_dyadic_clock_budget_20261210.md): phase order limits what can be synchronized. Here the long affine run and the large final valuation are frozen modulo Q before the real phase is varied.
- [Plasma ternary_digits.tex L146–203](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/ternary_digits.tex#L146-L203) shows that low source digits can be biased (already weights 16:4:1), so a uniform law cannot simply be assumed. The packet compiler gives deterministic residue control for this chosen rational family, not source digit equidistribution or integer-trajectory descent.
