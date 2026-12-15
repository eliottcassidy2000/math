# Sliding a binary Gilbreath cut: separate feasibility from physical matching

[Cauchy's adjacent-cut theorem](https://github.com/eliottcassidy2000/math/blob/146cde2b762703ba6b7ddde18d150defb54591e9/research/gilbreath-adjacent-cut-equal-trace-exclusion.md) says independently feasible equal traces at adjacent cuts force the folded suffix and the deleted bit to vanish. That algebraic exclusion fails for a different unit feedback. The physical exclusion persists for *every* fixed unit feedback, unless we transport the feedback rule when moving the cut.

Use t for the time variable, z=1+t, u=t²/z. Work modulo t^T. The wider initial suffix is B(z)=b₀+zB′(z) and has width L, while the deeper suffix B′ has width L−1 and the same terminal position. Put F=z^(−L)B(1+t), F′=z^(−L+1)B′(1+t). Thus F′=F+b₀ z^(−L). Note that B is the polynomial in the spatial suffix variable before the substitution z=1+t.

## A nearby feedback lets many more suffixes pass two cuts

For the fixed unit law R=hC with h=1+u, **both adjacent cuts are algebraically feasible iff b₀=0 and F is divisible by t³**, for T≥3. The candidate pairs for the two cuts here are allowed to be chosen independently. For a uniform L-bit suffix with L≥4, the simultaneous pass probability is exactly 1/16, independent of T.

To prove it, use the [boundary feedback matrix](https://github.com/eliottcassidy2000/math/blob/7ea8d49ba3e717c6a1b0a34e6bc887bec4dd32db/research/heraclitus_gilbreath_boundary_feedback_norm_and_rank_20261215.md) over F₂[[u]], in basis (1,t). Both width parities have no constant term in their image, so the two passes force b₀=0 and F′=F. At odd width the image is u times the whole module: after normalization by a power of z, the matrix is u times a unit matrix over the local ring. This condition is exactly divisibility by t². At even width the normalized matrix is [[0,u²],[1,0]]. Its image, after the common condition of divisibility by t², just requires that the t² coefficient vanish. Multiplication by the normalization's unit power of z cannot change that coefficient once the two earlier ones vanish. This is divisibility by t³, including when T=3. The L−1 remaining spatial bits project surjectively onto the first three jet coefficients when L≥4, proving the probability. For T≥4, B(z)=z(1+z)^3 is a simultaneous pass with a nonzero suffix jet.

## A physical shared terminal trace cannot choose independent witnesses

If both corridors really stay binary, the incoming words C,C′ at adjacent cuts obey C′=zC+b₀. At the first append their difference is b₀; at each later append it is the previous incoming bit at the wider cut, since that bit was written into the removed column. The terminal word R is the same on both cuts.

For **any fixed unit h**, if both cuts physically satisfy R=hC=hC′, then zC+b₀=C. Thus b₀=0 and the first T−1 coefficients of C and R are zero. The remaining top coefficient C is killed by U_(L+1)+h (each operator acts as identity on the last slot), so the entire original jet B(1+t) is zero modulo t^T. In particular the explicit nonzero-jet pass above cannot be physically simultaneous, even on a synthetic binary tape. This is a compatibility obstruction beyond the two feasibility tests.

## An exactly transportable rule

Move d cells deeper and let b_j be the initial bits omitted from the wider cut. Iterating the update gives
```
C_d = z^d C + P_d(z),
P_d(z) = Σ_(0≤j<d) z^(d−1−j) b_j .
```
If the wider cut tests R=hC+q, then the equivalent deeper rule is
```
R = (z^(−d)h) C_d + q + (z^(−d)h) P_d .
```
This covariant law keeps the *same* physical terminal trace and needs only the deleted prefix, not the whole suffix; shifts compose because the prefix polynomials concatenate with the powers of z. If one insists on keeping the identical unit rule across both cuts, (z^d+1)C=P_d. For d a power of two with d≤T, this forces all d omitted initial bits to be zero and the first T−d incoming bits to vanish, since z^d+1=t^d while deg_t P_d<d. For general d, the lowest order of z^d+1 is 2^v₂(d), giving the initial prefix guard before using the right-end equation.

Checked 12,264 adjacent independent feasibility cases through T=8 and widths through 10, by enumerating the original finite image. Also checked 80,640 shifted-cut identities by explicitly advancing binary suffix rows for widths and durations through six. The covariant rule is conditional on binary transport; it does not upgrade a hot integer carry or show an infinite supply on the true prime tape.
