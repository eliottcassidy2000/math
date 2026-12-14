# A two-factor internal anchor makes three-factor spectra complete in bad characteristic

This follows the [optimal repair with a unit-total external anchor](https://github.com/eliottcassidy2000/math/commit/097f33f2cc93af48b238c894e5e1cdcecee10aef) and the [three-factor obstruction from opposite flags](https://github.com/eliottcassidy2000/math/commit/fafde63e0f04218e3de078110f83f9182ca18e37). The latter shows length two can miss information. Here length three suffices to recover the **actual whole bank up to one common gauge** whenever neither flag is shared. In particular the calibration board need not be among the original boards.

Work over a field or finite DVR quotient R of residue characteristic dividing n. Let bars denote reduction to the residue field, e be the all-ones column, w=e^T, and J=ew. Two families are compared with the same board labels and the same permutation registers in every word.

## When a bank can build its own anchor

If an original board has unit total wA_i e, use it. Otherwise there exists a unit-total registered product of length two **iff** some reduced board fails to preserve the constant line L=span(e) and some (possibly the same) reduced board fails to preserve H=ker(w).

Indeed, select A_j for which w·bar(A_j) is nonconstant, and A_i for which bar(A_i)·e is nonconstant. Choose coordinates a,b where the former differs and c,d where the latter differs. Take a permutation P routing c,d to a,b, and P' exchanging those connections. The two candidate totals for A_j P A_i and A_j P' A_i differ modulo the maximal ideal by

    ((w A_j)_a − (w A_j)_b) · ((A_i e)_c − (A_i e)_d)

up to sign. This is a unit, so at least one of these two products is a usable anchor. Conversely, if all reduced boards preserve L, every word, even with arbitrary permutation registers, sends e into L, whose w-value is zero. If all preserve H, use w as the left eigenvector instead. Thus in either common-flag case **no word of any length** has unit total. This proves the exact criterion for bootstrapping this repair; it does not bound spectral word length in the common-flag case.

The criterion is visible from labeled traces. Plain trace equivalence leaves only a row-plus-column correction. Modulo the maximal ideal it shifts each margin vector by a constant (since n vanishes), so margin *differences* and the two flags are intrinsic to the trace transcript. The total of an actual product is also trace-readable: J is the sum of n cyclic registrations, so w C e = tr(CJ) is the sum of their traces. In particular the same named product anchor works in both compared families.

## The length-three cutoff when the anchor exists

Assume the specified family can build a unit-total anchor of length at most two. If another family agrees on all spectra of registered words through length three, write C and C' for their corresponding product anchors. All individual C/C' registered spectra are available at length at most two. By the [ramified unit-total classification](https://github.com/eliottcassidy2000/math/commit/25436e7d06c7a7c303b09f44d2d5f38af7b5f7a4), there is a conjugation I+tJ taking C' to C. Apply it to the entire competing family; it commutes with every permutation and hence preserves the transcript.

For each individual target, the now-common anchor and the target have all mixed traces of length at most three available. Use the [two-tree calibration](https://github.com/eliottcassidy2000/math/commit/097f33f2cc93af48b238c894e5e1cdcecee10aef): after ordinary target traces, 2n−2 suitably chosen mixed traces recover the target literally in this frame, even when it has zero total. Thus the two complete families coincide after that **one common** conjugation; all longer word spectra are determined. Conversely any common I+tJ conjugation preserves the full transcript. The third-word example in the cited obstruction has opposite flags and no unit-total original board, so this upper bound is sharp for the class.

This is a finite registered composition theorem, not an absolute descent statement. It concerns the spectra supplied to the decoder over R. In characteristic two it does not assert that the integral Pfaffian measurement itself implements these spectra without lifting.

## Replay

Generate two zero-total-mod-p matrices at each of (n,q)=(2,2),(2,4),(3,3),(4,2),(4,8); the final entry can always be adjusted to enforce the total. For each sample enumerate all registers and check that the unit-total existence bit equals the product of the two nonconstant-margin flags. A seeded exact replay checked 4096 pairs at each setting, with 0,0,1851,2355,2359 successes respectively; at n=2,p=2, a zero-total two-entry margin is automatically constant. The argument uses an individual assignment swap, rather than an independence assumption about the two flags.
