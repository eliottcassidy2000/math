# The hidden Gilbreath tie can be read at exactly two named top digits

In the [eight-prime chamber at 2,001,697](https://github.com/eliottcassidy2000/math/blob/416d306837b54d5668725212a6eed26c4bf77840/research/gilbreath_signed_chambers_saturated_wheel_and_conditional_prime_lift.md), the [wheel count](https://github.com/eliottcassidy2000/math/blob/153495cc4df16a3dec0e3e72c09f5b8144bb7297/research/ramanujan_gilbreath_tied_wheel_characteristic_polynomial.md) shows that the raw equations accept three times as many unit words modulo \(3^a\) as the saturated equations for every \(a\ge2\). Fix an already supplied lower word modulo \(3^{a-1}\), and restrict to candidates known to satisfy the raw ties. The verdict “lifts to the saturated ties at precision \(3^a\)” has the following exact named **top-digit** query budgets:

| Fault model (each label read at most once) | Fixed | Adaptive |
|---|---:|---:|
| clean |2|2|
| one marked erasure |6|4|
| two erasures or one arbitrary lie |impossible|impossible|

The clean pair is unique: labels \(0,6\), using zero-based indices. A pooled contrast of those two digits is one clean read.

## Reducing the actual chart

If the given lower word fails the saturated equations then the verdict is already negative. Otherwise choose any saturated extension of it to precision \(3^a\); such an extension exists by the saturated integer-kernel test. Subtract this known extension and divide by \(3^{a-1}\), so the unknown top-digit adjustment is \(z\in\mathbb F_3^8\). The original two outer ties are \(h_0=h_1\) and \(h_5=h_6\). In prime-label coordinates they reduce to
\[
z_0+z_1+z_2=0,\qquad z_5+z_6+z_7=0.
\]
The raw terminal row is three times the primitive form \(-h_1+h_2-2h_3+h_4+h_5\), so it puts no restriction on these top digits. The primitive equation reduces to \(z_1+z_2+z_6=0\), hence the target is \(z_6=z_0\). The unit condition is already fixed by the lower digits and places no restriction here. Labels 3 and 4 are free and irrelevant.

Each triple independently stores one designated trit as a direct read or as the negative sum of the two alternatives. To determine equality, each triple must determine its designated trit: wherever a trit has two possible values, freely set the other triple to make one value pass and the other fail. This proves the unique two-label fixed bank and clean lower bound. With one erasure, a fixed bank must offer the direct trit and both backups on each side. An adaptive protocol reads designated trits, consulting the two corresponding backups only after an erasure. For the adaptive lower bound, choose the first active triple probed. If its designated trit is asked first, erase it. If an auxiliary trit is asked first, answer and erase the next query in that triple. Either way that side must spend at least three reads, and the other requires one. Finally, an accepting and rejecting word can differ in just the designated trit and one auxiliary trit of a single triple. Erasing both or mixing the reports with one lie leaves the same transcript for both candidates, even adaptively.

## General linear dictionary for a last digit

With the lower residues fixed and one good extension subtracted, let \(W\) be the raw top-digit space and \(U\subseteq W\) the saturated space. A fixed coordinate menu \(E\) decides membership in \(U\) exactly iff
\[
\ker(\mathrm{pr}_E|_W)\subseteq U
\quad\Longleftrightarrow\quad
\dim\mathrm{pr}_E W-\dim\mathrm{pr}_E U=\dim W-\dim U.
\]
The first condition guarantees that no supported invisible variation carries a good point to a bad one. The second is rank-nullity. This is the observer counterpart to the projected coordinate ranks in the wheel's characteristic-polynomial count; a large multiplicity of false lifts need not require many marked probes. The [integer replay](gilbreath-tied-wheel-top-digit-probes-replay.js) verifies all fixed coordinate menus and the adaptive one-erasure optimum on the 81 relevant top-digit assignments. It reads residue alternatives in an actual prime chamber, not a claim that all alternatives occur on consecutive primes.
