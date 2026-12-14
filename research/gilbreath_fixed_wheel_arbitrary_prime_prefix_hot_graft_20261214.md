# No finite prime prefix plus finite wheel forces the Gilbreath edge

This complements rather than contradicts the [binary boundary guard](https://github.com/eliottcassidy2000/math/commit/4b0328c9629987d2b4591dc0781ce47baedbc4d4): it checks a different height budget and does not maintain a preassigned gap cap.

## The exact transverse transfer inequality

Let x_j(t) be column j, at time t of the neighboring absolute-difference array of any nonnegative gap tape. For all d≥0,

    x_(j+d)(t) ≤ sum_(k=0)^d binom(d,k) x_j(t+k).

For adjacent columns, x_(j+1)(t)≤x_j(t)+x_j(t+1) by x_j(t+1)=|x_j(t)−x_(j+1)(t)|. Iteration gives the binomial formula. Therefore if the tail column at distance d takes value at least H in every L consecutive times after T, the anchored column takes value at least ceil(H/2^d) in every L+d consecutive times after T (integer tapes). This uses an actual amplitude read, not just the parity or existence of hot cells. The universal factor 2^d is sharp: spatial initial tape a_j=2^j is a fixed row, and equality holds for every d,t.

## A periodic tail through any anchor

Fix any finite genuine prime prefix beginning at 2, any finite set of prime moduli, and any prescribed integer edge height B≥2. Let Q be the product of their odd members, enlarged if desired to contain 3,5,7. There is a strictly increasing integer continuation, eventually with bounded periodic gaps, whose synthetic labels are odd units modulo Q and whose anchored difference edge reaches height ≥B in bounded time gaps. The preserved labels are exactly the specified prefix; prime moduli coinciding with prefix labels are merely known exceptions.

Take any periodic half-gap wheel trap with a specified column attaining height at least 3 in bounded time gaps; a constructive choice is a period-Q shortest packed (6,6,z) tape from [the packing formula](https://github.com/eliottcassidy2000/math/commit/21d98c5b7705be329ef7731f11c98410db63d3d0) with [its simultaneous parity certificate](https://github.com/eliottcassidy2000/math/commit/41064a7943b95702327abe21c2e3a10fe48b330c). Alternatively use half-gaps (Q,Q,2Q) repeated, started at any allowed label: all label residues are unchanged and every column cycles through a nonzero period-three adjacent-XOR state in the alphabet {0,Q} after one fold.

Append one positive bridging gap to an odd integer in the required starting residue class modulo Q. Convert the tail to ordinary gaps by doubling its half-gaps, and multiply the tail gaps by R=1 mod Q, positive and large enough that 6R>(B−1)2^d, where d counts the ordinary gap columns before the chosen tail column, including the bridge. This preserves the residues of every tail label and scales every tail-column height by R. The transverse inequality proves the claim, quantitatively. In the simple (Q,Q,2Q) construction the unscaled ordinary tail height is 2Q, so replace 6R by 2QR and one can take L=2 after the first row. The sufficiently high anchor is the first ordinary difference of the prime list and its descendants, so this continuation really fails the leading-one criterion infinitely often.

This is a sharp obstruction to inferring the anchored leading-one conclusion from a finite genuine prime prefix and a fixed wheel alone. No periodic positive-gap tail passes every prime modulus, the needed cap depends on the anchor length and wheel, and no values after the genuine prefix are claimed prime.
