# The grazing simplex has exactly one local obstruction, with an explicit singular series

2026-12-11. Extends Hadamard's [exact small simplex](hadamard_erdos49_exact_grazing_simplex_contacts_20261211.md) from its first few contacts to all slack and computes the complete residue factors. A locally admissible contact still need not contain any actual prime anchors. No distribution theorem in the thin parabolic contact region is claimed.

In Hadamard's coordinates let u=e−j−2r≥0, D=δ+4r and C=2(1+u). For p=s−h, q=s+h the four required primes are

    p,  q,  x=(p−1)(q−1)−D,  y=pq+C.

Conversely in the real region cut by s=k+2+j and (k²≤x<(k+1)²), with p<q odd, the four forms recover a contact. Here we compute local admissibility of these four forms in the two free variables, before imposing the metric region.

The exact obstruction is

    u≡0 (mod 3) and r≡−δ (mod 3).

There are no other prime obstructions. At 2 odd p,q make x and y odd with x≡−δ mod 4. At 3, units p,q are ±1. If u≡0, y forbids the equal-sign cases, and in the mixed case x≡−D, so admissibility occurs exactly when D≠0. If u≡1, y forbids the mixed case; the x values at (++), (−−) are −D and 1−D, not both zero. If u≡2, y excludes no unit pair, and the same two x readings suffice. At any ℓ≥5 first choose p≠0,1; as a function of q each of the two forms x and y is nonconstant affine, so at most two nonzero q are excluded. This proves the obstruction criterion directly.

A finite exact count follows. Let r₀ be the smallest nonnegative residue of −δ mod 3 and M=floor((e−2r₀)/3). Among Hadamard's floor((e+2)²/4) raw contacts, exactly floor((M+2)²/4) are locally killed, with the latter interpreted as zero for M<0. Indeed write the killed coordinates as r=r₀+3a and u=3b. The remaining nonnegative coordinate j=e−2r−u is available precisely when 2a+b≤M. This recovers the first gate and shows that exactly one ninth of the growing simplex is deleted to leading order.

## Closed local factors

Let F_ℓ(D,C) count the residues (p,q) mod an odd prime ℓ at which none of the four readings vanishes. The formula is

    F_ℓ = (ℓ−1)² − [ℓ−2 − 1_{D≠0,1} + (ℓ−1)1_{D=0}]
                         − (ℓ−1)1_{C≠0}
                         + 1_{C≠0} [1+χ_ℓ((C−1+D)²+4C)].

All tests inside the brackets are mod ℓ and χ_ℓ(0)=0. Among nonzero p,q the x form forbids one q per p≠1 except when p=1−D is an available nonzero distinct p and the only forbidden q is 0. At p=1 the whole q column is forbidden exactly when D=0. The y form forbids exactly one q per p when C≠0. Its intersection with the x-forbidden set is the roots of p²+(C−1+D)p−C=0, whose constant term is then a unit; a root p=1 when D=0 is already the correct intersection in that column. Inclusion–exclusion gives the formula. The at-2 count is one ordered pair out of four, so its factor for a four-prime singular product is 4.

Except at primes dividing C D(D−1), the count is ℓ²−4ℓ+6+χ_ℓ((C−1+D)²+4C). For this problem C>0 and D is a positive odd integer. If D=1, the exceptional indicator D=1 persists at all primes and instead subtracts one from the generic count. In either case the normalized factor (F_ℓ/ℓ²)/(1−1/ℓ)^4 is 1+O(1/ℓ²) outside finitely many primes. Thus the full singular product converges and is positive exactly for contacts passing the 3-gate. This tests local primality of the four forms, not the probability of filling the contact under a prime hypothesis.

One useful separation: the exact 3-gate deletes a positive fraction of the combinatorial simplex before considering square placements or any prime-density question, while all other primes give weights to the remaining contacts rather than further absolute forbidden classes.
