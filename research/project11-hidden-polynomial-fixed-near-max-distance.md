# Exact fixed cost near maximum distance with hidden polynomial calibration

In the [polynomial calibration model](https://github.com/eliottcassidy2000/math/blob/d26a4b320f5e673459b46e5022ecd93082d59a09/research/project11-hidden-polynomial-calibration-one-lie-all-phases.md), work over F_q, use the full projective family of N=(q^d−1)/(q−1) distinct labels, and let each label have h distinct phases with r<h≤q. Put H=h−r, and g=q^(d−1). A fixed query bank of distance at least D against departure, where
```
D = Hg − δ > 0,       0 ≤ δ ≤ q−1,
```
has exact minimum size
```
hN − δ − r floor(δ/H).
```
Distance D guarantees verification against e lies and s visible erasures when 2e+s<D. This result is for fixed banks, not arbitrary adaptive trees.

## Reduce the fault margin to weighted active labels

If a label is queried at m distinct phases, a nonzero slope there gives exactly max(0,m−r) unavoidable disagreements with some genuine response. Indeed the difference polynomial has degree r and a prescribed nonzero leading coefficient; it vanishes on at most r sampled phases, and a product of r linear factors attains that many (or interpolate through all m when m≤r). The nuisance polynomials for different labels are independent. So there is never a reason for a fixed bank to use 1 through r phases of a label. Write w_ℓ∈[0,H] for the retained effective weight; the actual price is zero for w=0 and r+w otherwise. For any u≠0 the fully saturated distance is Hg, because precisely g projective labels are nonzero on u. Define deficits a_ℓ=H−w_ℓ. The target requires
```
sum_{ℓ(u)≠0} a_ℓ ≤ δ         for every u≠0.
```

## At small loss the deficit is global, not just directional

Any collection of at most q projective labels is simultaneously nonzero on some u. Indeed, each kernel has q^(d−1) vectors, all contain zero, and the union of q such kernels has at most 1+q(q^(d−1)−1)<q^d vectors. This uses elementary counting; repeated labels in a collection cause no problem.

If the total deficit were at least δ+1, select δ+1 deficit units. They use at most δ+1≤q labels. A u avoiding all those kernels gives directional deficit at least δ+1, a contradiction. Conversely total deficit ≤δ immediately suffices. Each unit of deficit saves one phase; completing a deficit of H at a label additionally saves its r nuisance reads. Thus the exact maximum saving is δ+r floor(δ/H), attained by exhausting as many labels as possible, then placing the remainder in one other label. The positive-distance assumption ensures the budget is below HN, so the allocation is available.

For example, with q=5, d=2, r=2, h=5, there are six projective labels, the saturated distance is 15 and the saturated cost 30. Reducing the target distance to 12 saves five reads (drop one full label); reducing it to 11 saves six. This jump is the fixed-bank counterpart of [stranded calibration in fresh adaptive erasures](https://github.com/eliottcassidy2000/math/blob/eccb04762d9c1f1f8fbbb612e1376c52ef60d4ce/research/project11-hidden-polynomial-calibration-fresh-erasure-matroid.md), but it saves nuisance reads by not opening the label at all. The small-loss threshold is sharp for the global-deficit argument: all q+1 labels in a projective pencil can never be simultaneously active. This is a finite observer theorem, not a statement about the source-selected Witt packet.
