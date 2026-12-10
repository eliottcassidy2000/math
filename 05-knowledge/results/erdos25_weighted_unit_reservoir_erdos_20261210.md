# Erdős #25: a weight budget instead of counting unit characters

**Status:** PROVED extension of the
[sparse spectrum](erdos25_sparse_unit_spectrum_erdos_20261210.md) and
[one-sided majorant](erdos25_unit_fourier_majorants_erdos_20261210.md)
lemmas. Unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25)
remains OPEN.

## Low-chart coefficient envelopes

At a finite cutoff X set z=(log X)^2 and L=log log X. As in those
lemmas, relax exact valuation tests at p>z to lower bounds; write
F_v for the relaxed Boolean hit function on the unit group.
Suppose P_v≥F_v are nonnegative unit polynomials of Haar excess
≤ε_X uniformly over v. All modes used have conductor ≤(log X)^B
for a fixed B.

For each low valuation vector ℓ=(v_p:p≤z), assume one has
nonnegative weights a_ℓ(χ) on the characters, such that
`
 |P̂_v(χ)| ≤ a_ℓ(χ)     for every v extending ℓ and every χ≠1,
 Σ_{χ≠1} a_ℓ(χ) ≤ A_X.
`
It suffices that ε_X→0 and log(2+A_X+L)=o(sqrt L).
There is **no bound on the number of nonzero coefficients**.
The harmonic upper bound holds with error o(1); the reservoir
forcing cost is O(log(2+A_X+L)/sqrt L).

## Proof

Fix the low valuation vector. Work with the exact independently
geometric harmonic product before imposing its decreasing cap.
Use the fair-prime flags in the range
[exp(sqrt(log X)),X], independently of the low vector. Set
k=ceil(C log(2+A_X+L)) and choose a uniform k-subset R of the
flags (discard the event that not enough flags occur). For any
single nonprincipal χ with the allowed conductor, Siegel–Walfisz
ensures Θ(L) expected separated flags. Concentration and
sampling without replacement give
`
 E_flags,R |∏_{p∈R} (1+χ(p))/2| ≤ exp(−c k)+exp(−c L).
`
The constants are uniform in χ. This is an **individual mean**
estimate; we do not require one subset to be good for all χ.

Force the increasing relaxed indicator up on R, and the product
cap down on R, then majorize the forced indicator by P_{v⁺}.
Conditional on all flags and bits outside R, the phase average
has Fourier error at most
`Σ_{χ≠1} a_ℓ(χ)·|∏_{p∈R}(1+χ(p))/2|`.
The weights see the low chart but not the high reservoir.
Averaging term by term gives error
O(A_X(exp(−c k)+exp(−c L)))=o(1).
The mean excess costs ε_X. To remove the forcing, charge only
the original bounded Boolean F_v and the cap, not the possibly
unbounded P_v. Their binomial forcing error is O(k/sqrt L).
The remaining Harris, Kubilius, and witness-restoration steps
are those of the preceding theorems. ∎

## Examples and a sharp limitation

One ordinary unit CRT coset at modulus D has coefficient magnitudes
1/φ(D) on the entire character group modulo D. Thus, when each
low chart reads at most one coset of a fixed subgroup (with the
coset allowed to vary with the high vector), A_X≤1 regardless
of how many characters are needed. Its conductor may be as large
as a fixed power of log X. Different low charts may even use
different subgroup conductors. Pointwise, a union of disjoint
cosets has a coefficient envelope obtained by summing the
individual weights.

One cannot replace the envelope by just
`sup_v Σ_χ |P̂_v(χ)|≤A_X` in the proof. If the forced high vector
can choose which Fourier directions carry weight, it can
concentrate on directions for which the chosen random reservoir
does not mix. The point of a common envelope, or a low-chart
measurable one, is to prevent precisely that adaptive choice.
This leaves the spectrum of general overlapping singleton
systems unresolved.
