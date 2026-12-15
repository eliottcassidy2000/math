# An odd zero-toll plateau must extend in both physical directions

Combine the [common borrow-free window](https://github.com/eliottcassidy2000/math/commit/43aa9a2757f27bd0ed98de3bdc26a44f2e0898ac) with the [three-unit odd-height localization](https://github.com/eliottcassidy2000/math/blob/3406b024e99d5f1888c147a2b004d3e1a48d5871/research/gilbreath-moving-newton-rank-localizes-turns-to-zero-toll-odd-plateau.md). For a hypothetical first failure of odd height and a larger-parent route losing exactly three units, at the certified width P=8192 and cutoff 134,482,470, the single constant odd-height plateau contains at least **2728 internal zero-toll steps in each of the two directions**. The relevant width is the transverse extent *inside the plateau*, not the distance of the raw origin from an edge or the number of turns elsewhere.

## Mark and shift only the active span

Use the [moving Newton basis](https://github.com/eliottcassidy2000/math/commit/da0a0b60b4c7fcd9f177d86325170d13f9e17e5c) on the raw terminal collar. The last compulsory wall toll is outside this comparison; the two other unit drops leave exactly one consecutive interval of steps whose marked heights before the step are odd. Its last step is the exit drop, the others all have zero toll. The terminal marked parent is even.

In one orientation let A be the number of shifts in this odd-before-step interval, including the exit if it shifts. The constant-coordinate runs that contain odd steps have at most A+1 occupied positions (the path is monotone and cannot return to a column). At each occupied position there is at most one consecutive odd nonshift interval. Its telescoping cost is at most two shifted Newton pulses, all at that position plus one. Across the whole plateau those pulse offsets therefore span at most A. The other potential pulses come only from shifting steps with an odd toll, at most two, which may be at arbitrary offsets. There is no terminal endpoint pulse.

Translate the anchor clock so the smallest **plateau** pulse offset has low digit zero. If A<P, keep the consecutive residues A,…,P−1. Every plateau pulse is now borrow-free over this window and contributes rank at most one. The two outlying shift pulses contribute at most two directions each, regardless of their locations. The anchored prime rows in this consecutive window have rank P−A: independently align the raw width-P blocks at the start of the window and keep the needed columns. All samples can be taken inside the certified raw prefix, where the Newton extension agrees with actual prime-gap parity. Changing the spatial origin merely chooses another of the certified phases; restricting to the common window does not require a different completion for each pulse. Reflection reverses the row and column order and uses the mirrored alignment.

Thus
```
P−A ≤ 2(A+1)+4,  so  A ≥ ceil((P−6)/3).
```
If A≥P the conclusion is automatic. Apply the same argument in the reflected orientation to count the other direction. At P=8192 each direction occurs at least 2729 times in the odd-before-step interval. Removing the one exit step loses at most one from either direction, giving at least 2728 internal steps of each kind, at least **5457 internal zero-toll steps in total**. More precisely, the direction not used at exit still has at least 2729 internal steps.

This pays for displacement inside the same plateau that must carry most of the turns. It does not rule out a long turning plateau on the actual prime tape.
