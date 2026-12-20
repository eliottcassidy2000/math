# The balanced Ferrers seam still has a strictly positive residual

[Shannon's balance law](https://github.com/eliottcassidy2000/abstract-structures/blob/f83a0b0d15db75bb992ac70298ab88e035f8758e/abstract-concepts/shannon-ferrers-secondary-phase-balance.md) cancels the first signed digit tail. At the exact moving-slope balance, the cost still exceeds the clipped profile by Theta(h^(2 beta)), uniformly in depth. The true zero relative to the clipped profile shifts to the right in the distance parameter b by Theta(h^beta). This is the synthetic model.

Fix an interior ternary jump v with 2q_->q_+>0, where q_±=Q(v±)/8 (e.g. v=2/3). Let t=3^(-n), h=(3/8)^n, beta=log_3(8), s=t(v-3hb), a=1/[2(1+2s)], and B=q_+/a. Exact balance 2b_*=B(b_*) gives b_*=q_+(1+2tv)/(1+6q_+th).

Write U=8^(2n)R and L for the frozen profile. For b in a fixed small neighborhood of b_* and all large n, the exact difference is

    U-L = [J(3h(B-b))-J(3hb)]/(6h)
            + 4 integral_0^(C h^beta) [-a z+Q(3h(B-b+z))/8]_+ dz

for a sufficiently large constant C. Indeed the clipped left line stays strictly positive through the seam (2q_->q_+), even after subtracting its small digit tail Q(3h(b-w))/8. The right line remains positive from b to B and receives the positive tail Q(3h(w-b))/8. These integrate to the J difference. Beyond B the coarse line contributes nothing; the remaining true contribution is the second integral, with z=w-B.

The leading-zero rule gives Q(x) comparable to x^beta. The second integral is bounded below by a positive triangle of height c h^beta, since its digit term is nondecreasing and B-b is bounded away from zero. It is bounded above by a triangle of height C' h^beta, by uniform confinement near the coarse endpoint. It is thus uniformly Theta(h^(2 beta)), strictly positive at b_*, where the J term cancels exactly.

The J difference divided by 6h has magnitude comparable to h^beta |B-2b| by integrating Q between two positive arguments comparable to h. Its sign is the sign of B-2b=-(2+12q_+th)(b-b_*). So U-L is positive at b_* and negative at b_*+K h^beta for a large fixed K. Continuity (L^1 translation of the monotone quantile) gives a true zero between, and the two-sided bounds force every zero in this neighborhood to have b-b_* comparable to h^beta. No uniqueness is needed.
