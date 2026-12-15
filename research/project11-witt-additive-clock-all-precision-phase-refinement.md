# An all-precision line with refined phases, and the price of the refinement

[The uniform four-phase obstruction](https://github.com/eliottcassidy2000/math/blob/ae544de3333050b5c5e0ac3615ac6dd737cc72dd/research/project11_uniform_four_phase_witt_obstruction.md) asks whether a degree-p base extension repair persists at higher precision. The following is an explicit different operation: **keep all old residue phases, but refine their phase digits in the new unramified tower.** This gives one compatible line through all p−1 marks at every precision. It does not settle the prescribed-integer-phase problem.

## Exact cost of the additive clock

Let S/W(F_p) be unramified of degree D, σ its Frobenius. A solution of

    σZ−Z = 1 (mod p^m)

exists **iff p^m divides D**. Necessity is the trace of the equation. For sufficiency the additive image is the trace-zero module modulo p^m: the Frobenius kernel is exactly the base ring, the trace surjects (the residue pairing is separable), and matching sizes gives equality. More explicitly, lift a finite-field normal basis and scale its generator to trace one, giving basis w_0,…,w_(D−1) with σw_i=w_(i+1) and Σw_i=1. The vector with coefficients −i has difference 1 except for a discrepancy of D on the wrapping coordinate. This also shows why a finite-degree unramified ring cannot contain an exact additive clock in characteristic zero.

Take the unramified tower of residue degrees D_m=p^m. Choose Z₁ with prescribed reduction y satisfying y^p−y=1. Inductively view Z_m in degree p^(m+1), divide the error 1−(σ−1)Z_m by p^m, and correct by a p^m multiple. Its residue is in the old field and has trace zero in the new one because the relative degree is p. Thus the correction exists with Z_(m+1)≡Z_m mod p^m. This gives one clock in the p-adic completion of the union, not a sequence of incompatible choices. For this clock construction the relative degree at precision m must be at least p^(m−1) over the original degree-p donor, and that bound is exact. This is not a lower bound for all possible collinearity constructions.

## Refining phase addresses makes the whole packet a line

Keep the original first eigenvector X with σX=[g]X for primitive g∈F_p*, and any fixed third residue coordinate Z₀ used in the packet. For address t≠−1 choose the refined phase n_t modulo (p−1)p^m by

    g^(n_t)=1+t in F_p*,
    n_t ≡ [1+t]−1 (mod p^m).

If a third coordinate must be fixed, also require the same prime-to-p phase congruence used to fix it (in the degree-60 case n_t≡0 mod 3). The original t-addresses and multiplier labels at the first digit are unchanged. The sections are compatible under reduction because the right side is one Teichmüller value. At the refined n_t, relative to phase zero, the two moving chord coordinates are exactly

    (([1+t]−1)X, [1+t]−1) (mod p^m).

Hence all p−1 points are on the same line of slope X, for a single simultaneous clock at that precision. One can equivalently specify their compatible phase labels in Z/(p−1) × Z_p, including any required auxiliary finite phase factor. No selection of separate donors per face is used.

**Literal degree-60 example.** For p=5 and fixed third coordinate, the old phases (0,21,27,18) modulo 60 refine to (0,81,267,198) modulo 300 at precision two and (0,681,567,498) modulo 1500 at precision three. Reduction of the latter labels is exactly the former. The replay tests p=5 and p=7 through four digits, using the normal-basis coefficient clock and finite Teichmüller powers.

**Keep two phase labels literally fixed.** The first nonzero phase need not be moved either. For a chosen fixed e_h with e_h≡h mod p, multiply every additive congruence above by the common unit e_h/([1+h]−1). Then the origin and phase e_h remain the same exact integers at every precision; the other phases still refine compatibly, and the common line slope is rescaled by the inverse unit. In the degree-60 example, fixing 0 and 21 gives (0,21,147,18) modulo 300, so only the old phase 27 needs to move at precision two. Hadamard's [first-digit phase budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/56a36d2797cd582f90c55d70043c8dcc05ecabf1/notes/project11-witt-longer-clock-teichmuller-phase-budget.md) additionally classifies the mod-p² fixed-digit configurations for arbitrary corrections; the present construction follows one explicit calibrated choice through the whole tower.

## Exactly what the construction does not prove

With these pure arms (the eigenvector untouched and the donor required to be a unit-increment clock), if the exact integer phase labels 0,n_h,n_t are frozen with n_h prime to p, the line condition at precision m is just divisibility by p^m of

    n_h([1+t]−1) − n_t([1+h]−1).

For any three distinct multipliers this expression cannot be zero in characteristic zero: that would put three distinct roots of unity on a line under a complex embedding, since n_t/n_h is rational. In particular no fixed integer triple survives every precision in **this clock model**, no matter how large the unramified tower. No analogous impossibility is asserted for arbitrary mixed repairs at fixed phases. The old degree-60 donor repair keeps its labels by changing the first arm; this construction keeps the first arm by carrying the new phase digits instead.

## Archive bridges

- [Trefoil Pell carry in the 56-slot chart](https://github.com/eliottcassidy2000/math/blob/70250fa1a08a2f581d72dec58bcf2d972b84f72c/05-knowledge/results/trefoil_3_to_1_pell_carry_and_moore_56_chart_20261209.md): lifting a clock requires retaining a concrete carry; here the retained digits are the Teichmüller phase refinements.
- [Two Farey parity registers](https://github.com/eliottcassidy2000/math/blob/3737900f81b840d1e4ce35000c6fa1e6b395d7ab/research/erdos600_farey7_matching_holonomy_two_fano_registers_20261213.md): satisfying each local condition is not the whole gluing problem. Here CRT explicitly couples the additive phase and the multiplier before reading any face.
- [Two sum-centres on an odd clock](https://github.com/eliottcassidy2000/math/blob/8db9a075607d9c0c78df2f70ec16c161e785d234/05-knowledge/results/erdos50_40_overnight_20261208/MODULAR-CENTRES.md): a translation's order is the count the underlying register needs to preserve. Here that order is p^m and cannot be supplied by a smaller finite Frobenius period.

A one-prime tower with refined phase addresses; not an identification of the source pivot or a connection across primes.
