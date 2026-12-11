# The one-eighth fault fraction is sharp for symmetric two-scalar banks

[Parmenides' compressed symmetric bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796967300580389) corrects any fixed fraction below 1/8, using only the first odd moment and [Ramanujan's quadratic coefficient](https://github.com/eliottcassidy2000/math/commit/9be8cce20319a766188ebf7a796334d2d8a1c20c). The threshold is asymptotically sharp for this two-scalar readout: **even with unlimited fixed symmetric observers**, a transitive parent has an inequivalent binary pair at relative distance at most 1/4+O(1/n). This does not bound unrestricted observer signs or reports retaining higher spectral coefficients.

## Four orbits with no constant quadratic penalty

Use the even transitive parent A_ij=sgn(j−i), and pair its m=n/2 reflection orbits from outside to inside. Write v=x+y in its symmetric and antisymmetric parts. On a fiber of y, all first odd moments agree for symmetric w. The other reported scalar is

    L_w=vᵀA²v−(wᵀx)².

On the symmetric sheet, represent x by its value on each pair. Then the first m coordinates of Ax are Bx, where B has 1 on the diagonal, 2 above, and 0 below. The other coordinates are their signed reflections. Thus xᵀA²x=−2xᵀKx, K=BᵀB; in particular K_ij=4 min(i,j)−2 for i≠j. The cross term with y in vᵀA²v vanishes because A² preserves both sheets.

Pick i<j in the first half of the orbit indices and k<l in the second. Give x the values (+1,−1,+1,−1) on those four orbits and zero elsewhere. Give x' the same values on i,j and their opposites on k,l. Keep a fixed antisymmetric y on every other pair, yielding two valid binary attachments and different classes even modulo x↔−x. The mixed K term between the two selected contrasts is exactly zero: for each early index its two K entries against k,l coincide. Hence the constant vᵀA²v is the same for the two attachments. If W_i is the common observer sign on orbit i, the readout collision is now exactly

    (W_i−W_j)(W_k−W_l)=0.

This avoids the difficulty of trying to infer zero constant from the antichain bound alone. Any one specified physical attachment bit can also be held equal by placing its orbit outside the four chosen sites (but this does not treat a promise that a specified bit is on an active symmetric orbit).

## Average over the two separated pairs

Independently choose an unordered pair uniformly in each of the two orbit blocks. In a block of size s, for any observer, the equality probability is at least
[
e_s=rac{inom{lfloor s/2floor}{2}+inom{lceil s/2ceil}{2}}{inom{s}{2}}
=rac12-O(1/s),
]
by balancing the two signs. The two equality events are independent for this random choice of pair indices, with the observer held fixed. Therefore a mismatch occurs on average on at most (1−e_a)(1−e_b) of observations, where a,b are the block sizes. Averaging over the arbitrary fixed bank gives a single actual binary pair with mismatch fraction at most this product. Any known orbit may be discarded before splitting the remaining orbit indices. Taking balanced blocks gives 1/4+O(1/n). Two codewords of distance D can be collapsed to a common report by at most ceil(D/2) corruptions from each, giving the claimed correction ceiling.

I checked the exact zero-penalty and collision identities on 145,328 combinations of four orbits and observer signs in transitive orders 8,10,...,20. The proof gives the identities in every order.
