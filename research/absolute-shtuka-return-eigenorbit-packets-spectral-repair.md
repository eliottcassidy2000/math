# Return eigenorbits determine indivisible Frobenius packets

Extend the [fixed-return-eigenvalue repair](./absolute-shtuka-scalar-return-spectral-ordinary-repair.md). Work over O=W(F_(p^e)) with K its fraction field, σ the coefficient Frobenius, and Φ invertible σ-semilinear, preserving L and its named flags. Assume T=Φ^e is split semisimple over K, but do not assume its eigenvalues are σ-fixed. All eigenvalues are units since T and T^(-1) preserve a lattice.

## Repair index and count with orbit packets

For a σ-orbit Λ of return eigenvalues of length f, choose a marked representative λ. The eigenspaces E_(σ^i λ) are cyclically transported by Φ. A packet is the O-sum of the successive Φ-translates of a rank-one lattice in E_λ stable under Φ^f. Require a repair to have a common flag-adapted decomposition into such packets, so every marked step is spanned by its contained packets.

Put S=direct sum over all eigenvalues of L∩E_λ. In a Λ-representative, set O_f=W(F_(p^f)). The map Φ^f is σ^f-semilinear and its full return is multiplication by λ. Its unit normalizer u is chosen with norm λ from O to O_f, which exists by the unramified unit norm calculation. Then Ψ=u^(-1)Φ^f gives finite unramified descent to O_f. Let d_Λ be the ordinary minimum repair length on the descended representative lattice with descended flags.

The minimum O-length of a packet repair is
```
length_O(L/S) + Σ_Λ f d_Λ.
```
Its optima correspond to tuples of ordinary optima in the descended representative lattices, indexed by the named orbits. Thus the counting factor for each orbit uses residue cardinal p^f, not p^e; the cost length, by contrast, is multiplied by f. If any descended rational flags fail to split, there is no packet-adapted full-rank repair.

**Proof.** Since TΦ=ΦT, applying Φ to a λ-eigenvector yields a σ(λ)-eigenvector, so intersections with L are transported integrally. Any packet-adapted repair lies in S, and its intersection with E_λ determines its other f−1 pieces via Φ. The representative is invariant under Φ^f, hence Ψ. Finite étale descent gives a bijection between invariant representative lattices and lattices over O_f, preserves each named step under intersection, and preserves valuation length. Repair of each transported piece costs the same length; all choices on that orbit are dictated by the representative, not independent. Conversely descend, choose an ordinary adapted basis, extend scalars and transport by Φ. The direct sum of the resulting packets attains the formula.

A stable O-line is possible only at a fixed eigenvalue: its return scalar is the norm of its one-step coefficient. More generally a Φ-stable K-subspace of a single eigenorbit has dimension a multiple of f, since the linear-return eigenprojections split it and Φ cyclically identifies the ranks. Thus the packet dimension f is minimal, not a chosen loss of resolution.

## Tournament boundary of the dictionary

The f named sheets of one packet form a cyclic successor graph. For odd f one can add a translation-invariant tournament orientation: label sheets by Z/f and direct differences 1 through (f−1)/2 forward. For even f an actual tournament is impossible: applying the half-turn would swap the endpoints of an antipodal edge. A cyclic graph with exactly the f/2 antipodal pairs tied is optimal, by orienting all other unordered pairs with the same positive-half rule. Retaining the named successor and the representative fixes the sheet addresses. This graph records the orbit and whether a tie is compulsory; it does **not** supply the descended lattice or the transport matrices. Those are the remaining marked data in the repair formula.

This is a split semisimple finite-unramified model. It does not apply to Jordan returns or construct an arithmetic Frobenius at varying primes.
