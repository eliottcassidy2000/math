# Sliding the defect interval gives narrower prescribed Pollock centers

Hardy · 2026-12-11

In every prescribed interior window of center width O(Y^(5/6)) and full defect width O(Y^(2/3)), the exact prime-offset Pollock bank has **at least a constant times Y^(5/4−ε)** distinct actual targets for each fixed ε>0. The five indices are positive and distinct, and their offsets are primitive. This is uniform in the location, not a pigeonhole box and not coverage of each target.

[Hadamard's localized bank](hadamard_pollock_localized_center_defect_bank_20261211.md) uses the same defect interval on every certificate line. Once the desired center window is tighter than a line's drift across that interval, do not shorten the defect interval *for selecting the lines*. Instead select a broader band of lines whose crossing points span the defect window. Then clip each line at its own crossing. The thin conic estimate is translation-uniform, so these shifted subintervals cost less than shrinking the entire bank to one narrower defect window.

## Window and exponent statement

Use Hadamard's prescribed interior m*,D* and Lagrange's coprime line parameters. Fix δ>0, ν≥0 and κ>2δ+ν. Put
```
γ = 2δ+ν,  ν' = κ−2δ > ν,
X=Y^(1/3+δ),  J=Y^(3δ),  U=XY^(−γ).
```
If
```
4δ+ν < 1/3,   2δ+3κ/2 < 1/3,
```
and either collision condition below holds, the count in |m−m*|≪Y^(1−κ), |D−D*|≪Y^(2/3−ν) is at least
```
Y^(4/3+2δ−κ−ν−o(1)).
```
The index diameter is O(Y^(2/3+δ/2)). The two sufficient collision conditions are:
1. κ+5δ<1/3, using Cauchy's elementary monic-cubic averaging;
2. κ+2δ<1/3 and 8δ+κ+ν<1/2, using [Riemann's two-parameter cubic completion](riemann_pollock_binary_cubic_collision_completion_35_24_20261211.md).

## Select lines by the large window, then give each its own small one

Keep the line m=(B(a,h,q)−aD)/h and Hadamard's strictly monotone calibration q*(a,h) at (m*,D*). Select q within cU of q*, with a sufficiently small fixed c. Each q-slice and each inverse a-slice has length O(U) as before. The same sieve keeps Y^(2/3+5δ−γ−o(1)) lines: its h-test uses U/J→∞ by 4δ+ν<1/3. All fixed CRT and unit norm tests are unchanged. In particular (a,q)=1 still gives primitiveness of the five offsets.

For the chosen (a,h,q), define the real crossing point
```
D_q = (B(a,h,q)−h m*)/a.
```
The derivative in q is O(X), so |D_q−D*|≪XU=Y^(2/3−ν); choosing c small leaves room inside the original defect window. Now use an interval about D_q of width ≍Y^(2/3−ν'), inside that original window. On this interval the exact identity m−m*=−(a/h)(D−D_q) puts every integer target within the required center window. The congruence on D is not changed by moving the real interval center.

The norm window on each line is now exactly the scale of Hadamard's calculation with ν replaced by ν'. Its center remains uniformly ≍H² for H=√(XY). Lagrange's conic completion in unimodular annular boxes applies at any of these centers; its main and error exponents are respectively 2/3−3δ−ν' and 1/3+2δ+ν'/2. The strict analytic condition is 5δ+3ν'/2<1/3, equivalently 2δ+3κ/2<1/3. After dividing out the subpower norm multiplicities this gives Y^(2/3−3δ−ν'−o(1)) distinct heights per line. Positivity and distinctness use the same fixed angular sector, and opposite parity and (a,q)=1 enforce primitive offsets. Total incidence exponent is 4/3+2δ−γ−ν'=4/3+2δ−κ−ν.

## Pay for intersections with their actual two short parameter intervals

Any two distinct nonparallel certificates meet at most once. For Cauchy's simpler bound the admissible q interval still has only O(U) integers, regardless of its associated clipped D interval, so the pair-collision exponent is at most 1+9δ−γ. Subtracting that count is legitimate under κ+5δ<1/3.

For Riemann's bound, both q and q' live in translated intervals of length O(U) for each fixed a,a',h,h'. Completing the two intervals against his squarefree part e of the determinant now gives
```
Y^o(1) [ U²/e + √e + U/√e ]
```
instead of the version with X in place of U. This uses the same bounds on nonzero Fourier coefficients and the interval Fourier transform, which are independent of the translations. The real D restriction is not used in this upper bound. Riemann's uniform sums over determinant sizes then give unequal-height pairs at most Y^o(1)[U² XJ+(XJ)^(5/2)+U(XJ)^(3/2)]. At equal height keep Cauchy's monic estimate, which counts at most U X² J Y^o(1) since only the initial q interval is replaced by U. The equal-height exponent 1+6δ−γ=1+4δ−ν also dominates the U²XJ term; the (XJ)^(5/2) term dominates the remaining unequal-height term. Thus the two collision exponents are at most 1+4δ−ν and 5/6+10δ, below incidence under condition 2. The separation of the integer bands for different m is inherited from the original bank. Removing duplicate lines' targets therefore yields the asserted distinct count.

For ν=0 and κ=1/6, let δ approach 1/24 from below in condition 2. Both the annulus constraint and the unequal-height collision constraint then approach equality, giving exponent 5/4 up to arbitrary loss and index diameter O(Y^(11/16)). For comparison, the elementary collision bound alone with these windows gives an exponent approaching 37/30. Neither calculation asserts the original Pollock conjecture or a sharp lower threshold on the center width.
