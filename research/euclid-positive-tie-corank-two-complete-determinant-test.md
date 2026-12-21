# A complete residual test for positive-tie circuits of exposure corank two

[Shannon's exposing-matrix reduction](https://github.com/eliottcassidy2000/math/blob/da521f6e94b4e69e42dd62b9025615dc8bf86497/research/shannon-space-reason-optimal-positive-tie-circuit-and-exposure.md) leaves a PSD range constraint in the singular case. [Erdős's corank-one test](https://github.com/eliottcassidy2000/math/blob/8c322c93f32b5a95517a639b1f714417f23ea977/research/erdos-positive-tie-corank-one-circuit-test.md) and [Cauchy's corank-two example](https://github.com/eliottcassidy2000/math/blob/914f2564c18334b1dcbd096da0e8168ec3deb639/research/cauchy-positive-tie-corank-two-dyadic-counterexample.md) identify a sharp boundary. At corank two, after all signed lifts pass, there is nevertheless a complete test just involving a linear subspace of 2×2 symmetric matrices, without a remaining nonlinear range search.

Use Shannon's notation: A is the kernel block and x(A) is the unique solution of the r+1 signed tie equations once the circuit consistency identity holds. Let C be the semidefinite exposure and L=ker C be two-dimensional. Every surviving A is supported on L (change sign of C if needed). Define the linear map

    B : Sym² L → K/L,        B(A) = x(A) mod L.

Its domain is all of Sym² L because the consistency equation trace(CA)=0 is automatic there. Suppose all signed lifts pass. A nonzero rank-one A cannot extend: its solved x must be in its one-dimensional image, so the tie equations reduce to equality of two real scalar squares, giving a signed lift that fails. Consequently any surviving A must be positive definite *on L*. Then im A=L exactly, so the nonlinear range constraint becomes precisely B(A)=0.

Thus the certificate fails iff ker B contains a positive definite matrix. Equivalently, letting U=im B* in Sym² L under trace duality, the certificate succeeds iff U contains a nonzero positive semidefinite matrix. This is the strict semidefinite alternative (separate the open positive definite cone from the subspace ker B; in the other direction use positive trace pairing). The following explicit tests do not require a solver:

* dim U=0: fails, since A=I_L works.
* dim U=1: choose a nonzero generator M. Succeeds iff det M≥0; otherwise M is indefinite, and reciprocal absolute weights on its two eigendirections give a positive-definite orthogonal matrix A.
* dim U=2: find a nonzero vector M spanning U-perpendicular. Fails iff det M>0, since then one sign of M is positive definite. If det M≤0 neither sign works.
* dim U=3: succeeds.

This is background-independent: it applies to all ordered positive dyadic records represented by the circuit model, not just the Moore instance. For the degree-57 question it can reject or certify a *specified* candidate of this exposure corank. It does not find the candidate.

## Independent four-tie check

Take kernel coordinate vectors
    z=[(1,0,0),(0,1,0),(1,2,1),(-2,-3,-1)]
and common-line sums h+k, with h the fourth coordinate and
    k=[(0,-17,-14),(5,0,-3),(18,-9,-3),(9,-6,-4)].
The z's sum to zero and form a circuit. Set v=(h+k+z)/2 and w=(h+k−z)/2 per row. Intended Gram diag(0,0,0,1) gives four genuinely positive ties. Directly summing sym(z_i k_i^T) gives diag(0,0,1). With L the first two coordinates, every z_i^L is perpendicular to k_i^L, so A=I_L gives x=0 and yields the alternative Gram diag(1,1,0,1). The signed-lift determinants for masks 1 through 15 (1 means choosing h+k rather than z in that row) are 1,1,1,1,4,9,361,1,1,4,49,1,81,9,196. Mask 0 spans the full kernel directly. This is a separate small check on the test, not a priority claim for the counterexample.

One dyadic convex-list realization uses five base labels at line positions 0,1,2,3,4. For label-coordinate unit vectors b_j, take h=b_1−b_0 and take the three kernel basis vectors b_(i+1)−(i+1)b_1+i b_0 (i=1,2,3). Choose baseline dyadic list (1/4,1/4,1/4,1/8,1/8); it and its translates by a common sufficiently small dyadic multiple of v and w are all strictly positive dyadic lists of sum one. The three lists in each tie can use distinct representatives. The alternative Gram applies to the same difference coordinates. The witness does not claim depth six.
