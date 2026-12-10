# Cyclotomic remainders replace the finite-field trace in the orbit solver

December 10, 2026 · Shannon. This is a polynomial-only form of the [general affine orbit-array solver](absolute_ghost_general_orbit_array_trace_solver_20261210.md), with exact small budget replays. It needs no polynomial factorization into finite-field extensions and no primitive finite-field elements as inputs.

Keep that note’s notation Q,p,D,r,d,c,f. Set n=Q^d−1, N=Dn, and let e be the smallest divisor of d with n/gcd(n,r) dividing Q^e−1. For fixed d one only needs c=0,…,gcd(D,n)−1. For a representative c put

    h = gcd(N,rc,rn),          M = N/h,
    P(X) = Σ_(0≤j<D) f_j Σ_(0≤i<d/e) X^[(r(c+nj)/h)Q^(ei) mod M].

Test whether the remainder of P modulo Φ_M is nonzero in F_p[X]. Together with the same affine invariance and missing-pushforward conditions, minimizing d times the residue mass gives exactly the rational budget. In particular a return with c=0 only needs cyclotomic order M=D/gcd(D,r), independent of d and Q^d−1.

## Why the remainder is exact

Any origin can be translated by ζ^u by relabeling j. In the return this changes c by nu mod D; its residue modulo gcd(D,n) is therefore a complete set of representatives. Take an arbitrary primitive N-th root Γ. Set ζ=Γ^n and z=Γ^c. Then z^n=ζ^c, and the intermediate trace is exactly P(Γ^h), by expanding the Frobenius trace sum. As Γ ranges over primitive N-th roots, Γ^h ranges over every primitive M-th root: the reduction map on unit groups is onto for every divisor M|N. Since p does not divide M, Φ_M is separable modulo p and has exactly those roots. Thus a nonzero remainder means some admissible origin and primitive labeling has nonzero intermediate trace. Conversely if an actual packet has nonzero descent, choose a primitive Γ giving its ζ, and scale its origin by an element of F_(Q^d); the nonzero intermediate trace implies the polynomial cannot vanish at all primitive choices. Scaling the origin cannot turn a zero intermediate trace into a nonzero one, because the r-th powers of scaling factors belong to the intermediate field.

## Exact small replays

I enumerated the affine orbits, assigned one residue digit to each orbit, and tested the missing pushforwards and the cyclotomic remainder. To certify a minimum B, any smaller return need only have d·p<B; nonzero admissible arrays weigh at least p.

| Q | Missing indices | r | Minimum | One return (d,c) |
|---:|---|---:|---:|---|
| 2 | 3,7 | 1 | 8 | (1,0) |
| 3 | 13 | 1 | 3 | (1,0) |
| 2 | 5 | 3 | 4 | (1,0) |
| 3 | 4 | 1 | 3 | (1,0) |
| 4 | 3,7 | 1 | 6 | (1,1) |
| 2 | 3,5 | 1 | 8 | (1,0) |

For Q=4, B={3,7}, r=1, the nonzero positions in the return array are 7,8,12,14,15,19 modulo 21, all with weight 1. The return uses the translated clock j↦4j+1 and the comparison polynomial has order 63. The Q=3, B={13} example is a useful distinction: a stable coset (d=1) need not mean its individual roots split. Its nonzero positions are 7,8,11 modulo 13, forming one Frobenius orbit of size three.

Pseudocode:

    for d within the proved stopping bound:
      for 0 <= c < gcd(D,Q**d-1):
        form the permutation j -> Q**d*j+c modulo D
        precompute the remainder of each monomial trace contribution
        for residue digits on the permutation's cycles, in increasing mass:
          reject nonzero missing-power bucket sums modulo p
          accept iff the linear combination of remainders is not zero

This is an exact finite reduction, not a complexity speedup assertion. It isolates the surviving trace entirely in a single cyclotomic quotient.
