# A head-conditioned variance certificate for the Fermat shift sieve

**Proved for Haar-random residue shifts.** This sharpens the two-phase calculation in [Lagrange's synchronized sieve](lagrange_erdos1209_squarefree_fermat_shifts_haar_phases_20261212.md) for [Erdős #1209(iii d)](https://conjectures.io/problems/erdos1209-erdos-1209-parts-iii-d). An integer shift is not sampled by this model.

Fix any finite head P of odd primes, including their sampled residues. Write A for the surviving set of profinite times, d for its measure, and L for its period. At an omitted prime p the clock has exact period T_p. Put

    h_(p,j) = measure(A ∩ {time ≡ j mod T_p}),
    C_p = Σ_(j mod T_p) h_(p,j)²,
    Q = ∏_(p∉P, p odd)(1−p^(-2)).

For the final surviving measure D, its conditional mean is dQ. Its conditional variance has the two-sided estimate

    Σ_(p∉P) [Q/(1−p^(-2))]² (C_p/p² − d²/p⁴)
        ≤ Var(D | head) ≤ Σ_(p∉P) C_p/p².

If g=gcd(L,T_p) and a_r counts accepted head residues modulo L that project to r mod g, then

    C_p = g/(L² T_p) · Σ_(r mod g) a_r².

In particular d²/T_p≤C_p≤(g/T_p)d². Thus the variance bound keeps exactly the head mass in the shared phase, instead of assuming independent clock phases.

## Proof

A residue at p either blocks nothing (probability 1−T_p/p²), or blocks one of the T_p phases j (probability 1/p² each). The conditional expectation of D given that one tail residue is Q/(1−p^(-2)) times d or d−h_(p,j), respectively. These single-coordinate centered projections for distinct primes are orthogonal and give the lower inequality by projection in L².

For the upper inequality, work first with a finite tail. Conditioning on all tail coordinates except p leaves a subset B⊂A and masses b_j≤h_(p,j). The conditional variance when varying p alone is (Σ_j b_j²)/p²−(Σ_j b_j)²/p⁴, bounded by C_p/p². The product variance inequality (Efron–Stein, equivalently orthogonal coordinate decompositions) bounds total variance by the sum of these conditional variances. The finite tail densities converge boundedly to D, giving the claim by dominated convergence. For C_p, each accepted residue modulo L pairs with a phase modulo T_p exactly when the residues match modulo g; each compatible pair has mass g/(L T_p).

## Consequences and limits

The first-order lower bound controls the same weighted tail as the upper to within an absolute factor: T_p is no larger than the odd part of ord_(p²)(2), hence T_p≤p(p−1)/2 and d²/p⁴≤(T_p/p²)(C_p/p²). A Chebyshev error bar around dQ follows without treating common phases as independent.

For non-Wieferich p, p divides the odd part of ord_(p²)(2). Consequently T_p is a multiple of ord_p(2), hence at least log₂(p+1). For fixed head data, the part of the upper sum from non-Wieferich primes p>Y is at most d² L · Σ_(p>Y)1/[p² log₂(p+1)]. The exceptional primes can be held separately, and their actual periods still enter the same formula. This does not assert a count of Wieferich primes, or transfer any estimate to one fixed integer shift. The obstruction in the integer problem is still the large-square tail for that fixed shift.
