# The minimal band tower for recovering wild unit coefficients

December 10, 2026. [Shannon's top-band inverse](https://github.com/eliottcassidy2000/math/blob/39a4862f77f43acfc5562a4ac1d5a5dd153b4e98/05-knowledge/results/wild_top_fourier_band_exact_marked_coefficient_inverse_20261210.md) leaves a precise space invisible at higher wildness. The lower terminal bands do exactly what is needed: each restores one successive missing quotient, and every nonzero quotient is independently necessary. No sparsity or positivity margin is needed for reconstruction.

Fix an odd p and e=p^α d with α≥1, p not dividing d. Put h=α+1 and g=gcd(e,p−1). Consider a finite positive mixture of charts u Z^e with a common known center and scale (remove them) and unknown nonnegative weights. Two unit coefficients are equivalent if they differ by an e-th power of a unit. This gives g p^(h−1) classes. The theorem recovers their total weights, identifying coinciding classes as required, from the primitive conductor bands of depths
    {2,…,h} together with depth 1 iff g>1.
No proper subset of this list recovers all weights. Other, higher bands can only repeat one of these observations up to a known scale, or read total mass; they cannot replace a genuinely omitted terminal quotient.

## Explicit inversion with the zero parent

Write M for total weight and σ for the corresponding signed or positive mixture of uniform unit e-power cosets, reduced modulo p^h. The cosets there are orbits under the order-(p−1)/g Teichmüller subgroup; each coset is uniform. Since h≤e, for every terminal n=1,…,h the measured primitive transform is that of
    (M/p) δ_0 + (1−1/p) σ
at conductor p^n. The zero parent at depth h−1 contains no units. Invert the top primitive band to obtain the difference between depth-h and depth-(h−1) conditional densities. At residue zero this difference equals (p^h−p^(h−1))M/p, so it gives M directly. No normalization from lower conductors is needed.

Subtract the delta term in each measured band and divide by 1−1/p. The result is the primitive Fourier data of σ. Its zero-frequency mass M is now known. If g=1, the residue law mod p on units is necessarily uniform of mass M, so the depth-one primitive band is already known. Invert the finite Fourier transform to recover σ, then sum over each unit orbit to recover its weight.

## Necessity and exact dimension of the missing ledger

At level n, the space of invariant real functions on units modulo p^n has dimension g p^(n−1). Under projection to the preceding level, the independent new mass differences have dimension g(p−1)p^(n−2) for n≥2. At level one with total mass fixed their dimension is g−1. Each such difference can be made into a signed perturbation supported on units at level h by uniform refinement. It has zero mass, affects only its own primitive band, and can perturb a strictly positive base background with either sign while keeping all weights nonnegative. Thus every stated band is necessary; omitting several loses exactly the sum of their dimensions. In particular the top-only invisible dimension is g p^(h−2)−1. For e=p this vanishes, recovering Shannon's one-band theorem.

Above depth e, the [valuation recursion](harmonic_exact_null_bands_all_shifted_monomials_20261210.md) repeats the terminal transform with factor p^−1 per block. At terminal depths h<n≤e the unit contribution vanishes, and only M/p remains. The same “recover mass, then recover detail” separation is what makes the [finite valuation renewal](https://github.com/eliottcassidy2000/math/commit/d8b1015a8f907f619710e76e852af82c526109c4) useful: later digits carry no new coefficient directions unless they descend to an omitted terminal band.
