# The universally dark poles are exactly the common Dirichlet block spectrum

[Euler's free-source test](./tournament-clock-free-source-bank-exterior-endpoint.md) rules out universal invisibility when a free endpoint or an adjacent free pair is available. The remaining geometry has an exact classification. A mode that **every** free-site source misses exists precisely when the free sites are isolated and interior, and its pole belongs to the **intersection of the Dirichlet spectra of all pinned blocks**. The intersection is taken in the physical pole parameter, not merely in unordered local phase indices. Each common pole gives exactly one dark direction.

## From masked mode to full-path zero pattern

Write K=A^(-1/2)R A^(-1/2) with R zero on the free sites. For a positive eigenvalue ρ, a mode v is invisible from all free-source costs exactly when x=A^(-1/2)v vanishes at all free coordinates. Since the positive cost cone has full linear span on F, including only positive sources gives the same universal invisibility test. The mode equation is
```
 A x = ρ^(-1) R x.
```
At a zero free coordinate the sum of the two neighboring coordinates is zero, taking the exterior boundary as zero. Two adjacent zeros therefore force the whole vector to vanish. This reproduces the endpoint and adjacent-free cases.

Assume now the free coordinates are isolated and interior. Split the path at those zeros. Every resulting pinned interval has Dirichlet boundaries and must solve its own generalized eigenvalue equation A_L x_L=ρ^(-1)R_L x_L. None of the intervals can vanish identically: zero there and the neighboring free balance would propagate an extra zero into the adjacent interval and through the whole path. Each block is a Jacobi pencil with positive masses, so its Dirichlet eigenvalue is simple and every nonzero solution has **both** end values nonzero. Necessarily ρ occurs in every block. Conversely choose an eigenvector in the first block at a common ρ. At each intervening zero, the next block can be scaled uniquely to make its first value the negative of the previous block's last value. This glues the entire full-path eigenvector, proving sufficiency and dimension one.

The full path has simple positive generalized poles as well: with the left boundary fixed to zero, the first nonzero coordinate determines the entire vector by the recurrence. There is therefore no mixing inside a higher-dimensional eigenspace that changes the count. Outside the common intersection, a generic single positive cost source sees all remaining poles (avoid finitely many orthogonality hyperplanes).

## Algebraic and experimental consequences

- In the isolated-interior case, take the ordinary gcd of the polynomials det(A_L−λR_L) over all pinned intervals. Its roots are exactly the universally dark **λ=ρ⁻¹** values. All roots are simple and positive. This converts a universal statement about cost probes into a named local spectral compatibility test.
- The visible pole count for a generic positive source is d minus the degree of that gcd, where d is the total pin count. If the pinned intervals have common length L and identical profiles, exactly L modes are dark. If just one interval has a mass-rescaled copy with disjoint spectrum, no universal darkness remains.
- A cost perturbation cannot unhide these common values. A positive perturbation of just one pin mass in any one block changes all of that block's simple generalized eigenvalues to first order: the derivative of λ in the normalized pencil is −λ times the square of that eigenvector's value on the moved site, and choosing an **end** pin guarantees the square is nonzero for every eigenvector. For a sufficiently small generic end-mass perturbation, every old shared value separates from that block, while no formerly distinct values collide. This is a different intervention from varying sources at fixed physical pins.

This is also the exceptional coincidence in [polarized residue peeling](./tournament-clock-multiport-polarization-recovers-pin-bridges.md): a common pole across all bridges and exterior intervals is the case where a residue may lack a safe labeled end. The theorem identifies the hidden state, not a universal impossibility of reconstructing parameters from the remaining rational data.
