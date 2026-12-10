# Infinitely many common parents have both 2H−1 and 2H+1 at one marked seam

December 10, 2026. The [one-outlier plus and minus chains](harmonic_chan_pak_one_outlier_binary_register_20261210.md) previously used different shapes. There is an infinite family of **one and the same parent** admitting both children by inserting a new backbone vertex at exactly the same location and choosing only its relation to the outlier. The parents have
    H=(2^(k−1)+3)²,    k≥4,
giving 121, 361, 1225, 4489, 17161, … . This is a genuine binary choice on one fixed marked seam, but its same-seam extension already fails at the next level.

## Exact one-slot insertion law

Use the one-outlier register: start (G,H,last)=(1,1,1) and read each backbone bit z by
    (G,H,last) ↦ (2G−z, H+z(G−last), z).
A bit 1 means the backbone vertex beats the outlier. For a prefix u let g=G(u) and b=last(u). For the suffix v write N(v)=sum_i v_i 2^(i−1) and t=v₁ (take t=0 if empty). Starting the same suffix at state (g,H(u),b) rather than (1,1,1) gives exactly
    H(uv)=H(u)+H(v)−1+(g−1)N(v)+(1−b)t.
Indeed the G difference doubles at each step with the same suffix digit, and only its first step sees a different preceding bit. Inserting z at this seam therefore changes H by
    Δ_z = z(g−b)+(g−z)N(v)+(b−z)t.
This is an arithmetic test for both children at one location: the two Δ values must be H−1 and H+1, in either order. It is more informative than knowing only the parent count, which cannot recover the two boundary states.

## The square family

Let D=2^(k−1), and choose length-k words
    u = 0 1^(k−3) 0 0,
    v = 0 1 0^(k−3) 1.
Then b=t=0, g=D+4, and N(v)=D+2. Directly from the register,
    H(u)=1+2^(k−3),
    H(v)=D+3−2^(k−3).
Thus H(uv)=gN(v)+1=(D+3)². The formula above gives Δ₀=gN(v)=H−1 and Δ₁=(g−1)N(v)+g=H+1. Consequently adding an unmarked vertex at the seam gives 2H−1 and adding a marked vertex at the **identical** seam gives 2H+1.

For example at k=4 the parent word is 01000101, its two children are 010000101 and 010010101, and their counts are 121, 241 and 243.

## The same seam does not simply iterate

Allow a second inserted vertex, still in the gap between the same old u and v. The four resulting insertion words 00,01,10,11 produce counts respectively
    4H−3,  4H+(D+3),  4H−(D+3),  4H+1.
This follows by applying the two-digit register before v: the final g becomes 4g−2w₁−w₂, and the added prefix H is w₁g+w₂(2g−2w₁), since the prior last bit of u is zero. For D≥8 the mixed words fall outside the four binary-target offsets {−3,−1,1,3}. Thus the two branches are real but the next gluing rule must change the seam or keep more state; we have not made a full binary tree of path counts.
