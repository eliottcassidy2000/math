# The 12-flip five-slab quintic fits in six slots per slab, sharply

Continue the [twelve-flip quintic and exponent theorem](https://github.com/eliottcassidy2000/math/blob/ea5f1b1e4eae3caaf8095ff70ec38dffb8418172/research/gilbreath-five-fixed-slabs-twelve-flip-quintic-and-binary-degree-transfer.md), in the same fixed-length large-separation regime. Five equally spaced slabs can pay a grade-five amount of order D⁴ in exactly twelve flips with only **six available slots in each slab**. No narrower equal-width slabs do so at this flip budget. Here “pay” compares two distinct-slot selections in the same lower-moment fiber, not necessarily the fractional center.

At local coordinates 0,…,5 in slabs i=−2,…,2, use:
```
                    1→2 | 4→0 | 2→3, 0→5 | 5→1 | 3→4.
```
Both selections can be half full in every slab using common untouched slots. For every integer D≥6, the first five moments (grades 0–4) agree and the grade-five difference is
```
                         D(D−1)(D+1)(D+2).
```
These are the centered signed lengths 1,−4,(1,5),−4,1 with effective adjacent center spacing D+1/2: their local midpoints are 5/2+i/2. The centered product is ((D+1/2)²−1/4)((D+1/2)²−9/4). Direct integer-binomial outputs were independently checked for D=6,7,24,173,10^6.

## Why every optimal trade has this shape

In the coefficientwise lock, write the five local first moments d_i. To obtain a nonzero coefficient of D⁴ at grade five, their vector is d=k(1,−4,6,−4,1), k a nonzero integer. All five slabs take at least one swap each. Ten flips are impossible by the cube obstruction in the base note, so with twelve there is just one double-swap slab, at some h. The effective midpoint m_i = (local second moment)/(2d_i) is well-defined even there. As in the base proof the three second-moment equations force m_i=a+bi; move the local origin by m_i, absorbing it into the common spacing and translation. All local second moments are now zero. At a single swap, this means the endpoints are centered.

The shifted third moments are d_i³/4 at the single swaps, with one possible deviation E at h. The two third-moment equations say these local values have both zero sum and zero weighted sum against i. Symmetry of d means the d_i³/4 part already has zero weighted sum, but its total is 90k³/4. Thus E=−90k³/4 and hE=0: the double swap is forced into the middle slab.

All single swaps have zero fourth moment in the shifted coordinates. The joint fourth-moment equation forces the middle slab's fourth moment to vanish as well. Its two added squared coordinates and its two removed squared coordinates now agree in sum and sum of squares, so the two squared-coordinate multisets are identical. The four distinct sites therefore form two centered swaps. If their signed lengths are u,v, then u+v=6k and u³+v³=126k³, hence uv=5k² and {u,v}={k,5k}. In particular at least 5|k|+1 physical slots are needed. At width six, |k|=1. Once the sign is fixed, the center of the middle slab must be 5/2, and the neighboring centers can only be 2 or 3 to fit their length-four swaps. The half-integer outer midpoints force slopes ±1/2. Thus the width-six solutions are exactly the displayed arrangement and its slope reversal, up to sign. Smaller fixed widths are excluded once D is large enough for the lock; no small-D cutoff is claimed.

This is the quartic-in-D analogue of the [three-slab quadratic lever width question](https://github.com/eliottcassidy2000/math/blob/783633d5dcba399cd3b0c8fa847ac35f2f625138/research/littlewood-gilbreath-three-slab-quadratic-lever-minimum-flips-widths.md). The Vandermonde step retains the named slabs, the affine shift is a common shear rather than five independent coordinate changes, and Newton's two-coordinate identity forces the actual distinct sites. It does not predict the available signs or establish a prime-gap estimate.
