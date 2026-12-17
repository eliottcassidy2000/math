# Relative price profiles: the missing curvature is an atom at infinity

[Euler's relative anchor](https://github.com/eliottcassidy2000/abstract-structures/blob/118aa3d1df8d3d0a59deac530180a553b55b4f69/abstract-concepts/gilbreath-relative-two-anchor-curvature-budget.md) leaves a possible negative limiting slope after subtracting the Brownian relative profile. It is not a proof artifact. A dilute square wave whose run length lies strictly between h and h² realizes that mode, and the mode is best viewed as a curvature atom at infinity. This gives the complete relative-profile class and accounts for *all* curvature charged by a two-price anchor.

Let K_h(r)=H_h(r)−H_h(b), with H_h the scaled, affine-centered true matcher and a<b fixed. Under the weak Brownian block law of variance v and a finite relative anchor excess E at (a,b), Euler's compactness gives subsequential locally uniform limits on (a,∞). Every such limit has the form
```
K(r) = (v/4)(1/r−1/b) + D(r),
D(b)=0, D finite, convex and nonincreasing on (a,∞).
```
Set ν=D'' and s=−D'_+(∞)≥0. The complete budget is
```
s(b−a)+∫_(a,∞) min(t−a,b−a) dν(t) ≤ E.
```
Conversely every such pair (s,ν) with finite budget gives a relative limit, with equality in the anchor limit at its actual budget. No absolute score bound is required.

## Why the infinity atom is observable

On a finite tape, once inverse price exceeds the entire take-all mismatch count, no omission is profitable and the centered score has zero slope. Thus its scaled curvature measure has total tail μ_h([r,∞))=−H'_(h,−)(r). For K_h converging locally uniformly on (a,∞), its slopes converge at every differentiability point of K, by the secant squeeze. On finite bands the corresponding curvatures converge vaguely to v/(2r³)dr+ν. Their tails, measured from any such regular r, converge to
```
−K'(r)=v/(4r²)+ν((r,∞))+s.
```
Thus on the one-point compactification at the upper end the missing mass is exactly sδ_∞. This is a local measure statement away from the lower boundary a: convergence holds against continuous functions on (a,∞] with support bounded away from a. The extended positive measure is locally finite there.

Euler’s anchor proof already gives D(a+)−D(b)≤E. Integrating its decreasing defect derivative expresses that drop as the displayed budget, because the atom at infinity contributes the full length b−a. Unlike an ordinary constant offset, this mode is detected by a relative anchor, but not by curvature measured on fixed compact bands.

## Attaining the infinite mode and the rest of the cone

For x=hr, an [odd square-wave slab](https://github.com/eliottcassidy2000/math/blob/54f764ab3eed6fdca911f0304ecd91073d39e1d3/research/gilbreath-periodic-slab-spoofs-same-tape-price-kink.md) of run length L has per-site baseline excess (1/2−hr/L)_+. Take h≪L_h≪h², odd, and use it in fraction f_h=sL_h/h² of the whole tape (omit this slab for s=0). The fraction vanishes; its contribution to H_h(r) on every compact positive-price interval is
```
s L_h/(2h)−s r.
```
The common offset may diverge, but subtracting its value at b gives exactly −s(r−b). Its single curvature atom has mass s at scaled price L_h/(2h)→∞, verifying the tail interpretation directly.

The finite part follows by the [square-wave superposition](https://github.com/eliottcassidy2000/math/blob/07e884ba138bed7e26fe6f5ec771d10cd501f37c/research/gilbreath-weak-brownian-arbitrary-positive-price-curvature.md) with an arbitrary-variance bare prefix as in the [complete absolute-profile classification](https://github.com/eliottcassidy2000/math/blob/fcf4fe7b7375beb3f92c9f958c5c25f3f36d8e66/research/gilbreath-complete-weak-diffusive-price-profile-classification.md). For a finite-budget ν, its relative defect is
```
D(r)=−s(r−b)+∫ [(t−r)_+−(t−b)_+] ν(dt).
```
The relative kernel is bounded at large t, which is why a finite first moment at infinity is not needed. Truncate ν to [a+1/j,j] initially. On any compact r interval strictly above a, the small-t tail vanishes identically once the cutoff is sufficiently close to a, and the large-t tail goes to zero by finiteness of ν((b,∞)). At r=a the positive kernel is bounded by min(t−a,b−a), integrable by the budget, so the anchor is also realized. Let j grow slowly enough that the total finite-slab fraction tends to zero, and choose lengths long enough for rounding and join errors even at the anchor. Adding the one escaping slab keeps the total exceptional fraction vanishing. Therefore the weak Brownian paths and all fixed-pattern frequencies retain the benchmark limits.

This identifies exactly what is invisible to comparing bounded curvature windows: a diverging common offset and a curvature mass escaping to infinity are **different** missing quantities. A relative calibration sees the latter. No prime limit or anchor estimate is proved.

Archive parallels: [Klein seam phase](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) distinguishes absolute and relative reads; [Moore path charging in genus](https://github.com/eliottcassidy2000/math/blob/5eea923b9517573bbc310ca899865eb0d892f0c3/research/parity-holder-surface-cycle-codes-log-genus-gap.md) puts unresolved mass into a boundary quantity; [paired endpoint Mellin wedges](https://github.com/eliottcassidy2000/math/blob/554af7ca88a343aa1b0a099438553c9d9e0afefb/research/hardy-littlewood-inverse-paired-endpoint-frequency-gain.md) use relative tests to cancel one nuisance before assessing what persists.
