# Named depth runs are spatial blocks after a Pascal change of basis

Take an integer half-gap triangle at any fixed depth n and reduce modulo 2. Write x for that depth-n parity row. At each named starting offset d, record the next L apices, beginning at depth n. Their word is

    A_d(t) = XOR_(j⊆t) x_(d+j),     0≤t<L,

where j⊆t means that the binary digits of j are a submask of t. The truncated Pascal matrix here is its own inverse: applying it twice counts intermediate submasks, giving 2^popcount(t−j) when j⊆t, odd only for j=t. This gives a spatial counterpart to the [stitched billion-prefix wall-neighbor run census](./weil-gilbreath-billion-stitched-anchored-run-spectrum.md).

## Exact outcomes, and probability only in the fair-bit model

For any finite set of starts and possibly unequal lengths L_d, prescribe a word at each d, all beginning at the same depth n. Independently Pascal-invert each word. The system is possible exactly when those inverted spatial blocks agree on overlaps. Its rank is the number of sites in the union of the intervals [d,d+L_d−1]; with independent fair bits on that union every compatible system has probability 2^(−rank). This is also true in a fair raw-input model: from a sufficiently long raw block to this finite depth-n row the XOR difference map is onto, by solving for the last source bit of each output from left to right. No claim of fairness for prime-indexed input is used.

* An all-zero depth run of length L is exactly an all-zero interval of that length in the parity row at the *first* named depth.
* An all-one depth run is exactly the spatial marker 1 followed by L−1 zeros. Thus if such a run starts at (d,n), no other start at (d+e,n) with 0<e<L can even have leading bit 1. Simultaneous all-one runs require disjoint inverted intervals. All-zero runs, by contrast, may overlap and cost only the size of the union.
* More generally for a run starting at depth n+t the same statement holds there, rather than in the row at depth n with an unshifted source. In a verified binary integer region these are statements about the exact heights, and for an odd prime, divisibility runs are exactly the all-zero case. Outside that region they are parity statements only.

For example two length-24 zero runs beginning at the same depth and at offsets seven apart have exact rank 31, not 48. Two all-one runs with those same addresses are impossible. In the actual anchored census, the first length-24 zero run at depth 1,451,839 therefore also specifies 24 consecutive zero cells in the full integer row at that depth inside the certified region. Turning this into an infinite prime result requires control of those named deep spatial intervals, not just a fair-bit calculation or the observed histogram.
