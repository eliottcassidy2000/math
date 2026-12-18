# One higher polarized derivative resolves the four-pin nonreflection ambiguity

The [intercept-fiber theorem](https://github.com/eliottcassidy2000/math/blob/f2ad3e7ab1da45c34c84efb45d549f02bf02d005/research/tournament-clock-first-curvature-intercept-fiber-topology.md) shows that, on a symmetric four-pin bridge, the first curvature coefficient plus the intercept can leave two distinct positive solutions. The **next** polarized coefficient always separates them, and in fact separates the whole positive line even without the intercept.

Take the unbiased four-site pinned block with Dirichlet boundaries at the two free ports, nearest coupling 1. Let D be its tridiagonal Dirichlet matrix with diagonal 2 and off-diagonal −1; R=diag(R_1,…,R_4) is the unknown positive reciprocal speed vector. From the [polarized boundary correction](https://github.com/eliottcassidy2000/math/blob/536925d7df335461ce5f94520245f6384f014085/research/tournament-clock-multiport-polarization-recovers-pin-bridges.md) isolate this single block; other blocks are absent or known. Put G=D^(-1), and use the boundary vectors L=(4,3,2,1), U=(1,2,3,4), which are five times the endpoint Green columns. Then the first derivative of the block boundary resolvent reads LᵀRL,LᵀRU,UᵀRU up to the common factor 1/25; the next Taylor coefficient (not the raw derivative, which has a factor 2) reads

    A=LᵀR G R L, B=LᵀR G R U, C=UᵀR G R U,

with the same factor 1/25. The first reads have kernel exactly z=(−1,3,−3,1), since they are all quadratic-in-position moments. Thus two candidates with equal first reads have reciprocals on the same line R+t diag(z).

Choose just the higher **difference** A−C. On that line its derivative with respect to t is

    20(R_2+R_3),

where R_2,R_3 here denote the original two middle reciprocals. In particular the derivative is constant and positive throughout the positive line. For verification, G_ij=min(i,j)(5−max(i,j))/5, with i,j numbered 1 to 4. The directional derivative coefficient vector for A at a current diagonal is (0,24,−4,0), and that for C is (0,4,−24,0), by multiplying the two endpoint vectors through G. Their difference is (0,20,20,0); the sum of the middle components of z is zero. Thus the two middle reciprocal speeds, as a sum, control the separation even though the absolute line position was invisible to the first read.

This is an explicit one-scalar separator for the four-pin alias after polarization. A single *symmetric* higher read could retain a reflection ambiguity; the signed difference keeps the two endpoints named. It does not assert the same derivative order suffices for bridges of arbitrary length.
