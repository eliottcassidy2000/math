# One missing shear address: exact two-frame Haar law and a quadratic opening

2026-12-11. This gives the Haar mass for [Ramanujan's missing-address bank](ramanujan_irregular_shear_pencil_frame_switch_and_exact_onset_20261211.md), by applying the two-frame coarea law of [Kaczynski](kaczynski_detuned_shear_bank_haar_spline_and_secondary_frame_20261211.md) to the two distinct four-mark circuits. It is a real unimodular-lattice statement, not a finite-prime sampling estimate or a result about the actual single-seed Rule 30 cone.

Take marks `q=(0,1,2,4)`, offsets `qD+e_q` with `e_0=e_1=0` and fixed integer `e_2,e_4`. A Haar-unimodular lattice is successful when each shear finds a distinct primitive line of diamond length at most `T/√D`. Write `P_D(T)` for the probability, `d=|e_4−6e_2|`, `a=√(3/2)`, and `b=1/a=2a/3`.

For fixed `T<√2`, the limit of `D³P_D(T)` is the sum of the following two nonnegative contributions:
```
A: S((3,8,6,1), (T−1,T−1,T−1,T−1), d) / (3456 ζ(2)).
B: S((1,4,2,1), (T−a,T−b,T−a,T−a/3), ad/3) / (192a ζ(2)).

S(w,h,δ) = Σ_{J⊆{0,1,2,3}} (−1)^|J|
                  (Σ_i w_i h_i − δ − 2Σ_{i∈J} w_i h_i)_+³.
```
A term is zero if any of its `h_i<0`. The convergence of the scaled probability has error `O(D⁻¹)` uniformly on compact budget ranges below `√2`, for each fixed detuning.

## Phase diagram

The open supports begin respectively at `T_A=1+d/18` and `T_B=max(a,a(18+d)/24)`. Compare with the strict frame cutoff:

| Integral defect d | First frame below √2 | Opening |
| --- | --- | --- |
| 0–4 | A at 1+d/18 | Cubic |
| 5 | B at a | Quadratic: ε²/(12 ζ(2)) + O(ε³) |
| 6 | B at a | Cubic: 5ε³/(4a ζ(2)) |
| 7–9 | B at a(18+d)/24 | Cubic: 8ε³/(3a ζ(2)) |
| ≥10 | Neither | No mass below √2; no classification at or above √2 |

Here `ε=T−min(T_A,T_B)` tends to zero after the large-D limit. The displayed cubic laws for B are exact in a sufficiently small right-hand interval. In Ramanujan's example `d=8` the onset is `13/(4√6)` and the cubic formula holds all the way to `ε=a/48`. At `d=5` two thin constraints leave an interval of feasible ordinates; at `d=6` that interval closes to a point. The number of addresses and winning integral frame are identical for these two cases. So neither the size of a Helly witness nor the name of a frame predicts its mass exponent.

## Proof

Below the determinant-two cutoff, the initial three marks force either arithmetic basis coordinates `(1−q,q)` or the ratio `x_0/x_1=3/2+O(D⁻¹)`. In the latter the coefficient pairs at 2 and 4 are `(−1,3)` and `(−1,2)`. This is the frame selector in the two references. In the limiting coordinates `(z_0,z_1,B)` of Kaczynski, the four ordinates satisfy
```
A: R_4 − 3 R_0 + 8 R_1 − 6 R_2 = e_4−6e_2,
B: R_4 − R_0 + 4 R_1 − 2 R_2 = (a/3)(e_4−6e_2).
```
For B, `R_2=−z_0+3z_1+B+a e_2` and `R_4=−z_0+2z_1+2B+(a/3)e_4`. Thus switching between `(z_0,z_1,B)` and `(R_0,R_1,R_2)` has Jacobian 2 for A and 1 for B. The Haar factors in the first coordinates are respectively `1/(2ζ(2))` and `1/(4aζ(2))`: the physical determinant coarea contributes scale `D⁻²/ζ(2)`, and the basis equation in the anchor horizontal variable contributes `1/(2D)` or `1/(4aD)`. There is no multiplicity: at these budgets a chart cannot have two different primitive lines, by its determinant bound.

Reflect the ordinate signs toward the maximizing corner of the weighted box and write each inward slack as `0≤u_i≤2h_i`. The equation is now `Σ w_i u_i=Σ w_i h_i−δ`. Eliminate `u_4` (weight 1). Without upper caps the remaining three variables, weighted by `w_0,w_1,w_2`, form a simplex of volume `(Σ w_i h_i−δ)_+³/(6w_0w_1w_2)`. Inclusion–exclusion on the four caps gives the formula, with the factors above. The fixed errors in the ordinates and coarea are `O(D⁻¹)` on bounded coordinates; shifting a finite union of slab boundaries by that amount changes the limiting volume by `O(D⁻¹)`.

For B the total half-width against the relation is `8T−6a`. At `d=5,T=a` the coordinates `R_0,R_2` vanish, and the allowable `R_1` interval under `R_4+4R_1=5a/3` has length `a/12`. Increasing the budget by ε gives two widths `2ε`, while that interval length differs from `a/12` by `O(ε)` uniformly in the two shrinking coordinates. At `d=6,T=a`, the only active upper caps in the small inward simplex are of weighted sizes `2ε,4ε`, so its cubic numerator is `(8³−6³−4³+2³)ε³=240ε³`. At `d=7,8,9` every initial cap has positive length, so the numerator is `(8ε)³` near onset. For `d=8`, the first cap hit is `2(T−a)` at `8ε=2(a/12+ε)`, i.e. ε=a/36. In particular ε≤a/48 is a valid smaller window. Frame A opens cubically by the same simplex argument when d>0 and by homogeneity when d=0.
