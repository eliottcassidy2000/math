# One synthetic mark suffices for all repeating phases

For the positive p-periodic path masses and anchor solution x_0=0,x_1=1, include 0 and the right endpoint N in the set of required zeros. Group the required positions modulo p, retain the first representative a of every occupied phase, and let g be the gcd of all nonzero gaps (j−a)/p within those phases.

**Compression.** If there are no repeats, the representatives suffice. Otherwise choose any repeated-phase representative b. Retain the representatives and just **one** synthetic mark b+gp. This preserves the entire real dark spectrum. That synthetic mark lies within the original length N, since g is at most each positive gap in its own phase. With r occupied phases the compressed zero test uses at most r nonvacuous polynomials, because one representative is 0 and x_0=0 is automatic. This counts tests of the reference solution; the actual path endpoint has not moved.

The earlier [phase-by-phase reduction](./tournament-clock-mixed-phase-dark-pole-compression.md) and [shared-gcd/locked split](./cauchy-tournament-clock-mixed-phase-dark-pole-compression.md) provide the input. The extra step is to observe that locking is global even if one reads it at only one phase.

## Proof

Let Δ be the common period-transfer trace, and S_0=0,S_1=1,S_(h+1)=ΔS_h−S_(h−1). Cayley–Hamilton gives x_(a+hp)=S_h(Δ)x_(a+p) at any zero anchor. If all original marks vanish, then either a repeated anchor is locked, or all repeated gaps force a shared elliptic zero S_g=0 as in the shared-gcd split. In the first case every shifted zero vanishes, as shown next; in the second the new mark follows from S_g=0.

Conversely, once the representatives vanish, the synthetic zero says either S_g(Δ)=0 or x_(b+p)=0. If S_g=0, every requested positive offset is a multiple of g and the same sine identity restores each original mark. If x_b=x_(b+p)=0, two nonzero full states (x_b,x_(b+1)) and (x_(b+p),x_(b+p+1)) lie on the same vertical line and hence are proportional by a nonzero real scalar c. The coefficient sequence is p-periodic and its transfer maps are invertible. Applying the same recurrence backwards and forwards gives x_(j+p)=c·x_j for every j. Thus every representative zero, not only b, repeats with period p. No extra locked-phase checks are required.

## A checkable bound on the locked part

A locked parameter must have x_p=0 because x_0=0. Hence its locked branch is contained in the degree-(p−1) Dirichlet characteristic polynomial for one period. Positive masses give p−1 simple positive roots of that polynomial (the corresponding weighted tridiagonal matrix is symmetric after scaling and irreducible). Moreover any individually locked solution has at most floor(p/2) zero phases, because two adjacent zeros, including across the period seam, would force the state to vanish. Therefore if more than floor(p/2) phases are marked, the locked branch is absent and the additional mark can equivalently be replaced by the single scalar equation S_g(Δ)=0. These refinements do not assert that a periodic spectral model supplies a shtuka.
