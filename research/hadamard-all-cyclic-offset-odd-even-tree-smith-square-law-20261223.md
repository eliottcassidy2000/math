# Pass210 — all cyclic sizes: odd/even tree and tame Smith square laws
Roots: cyclotomic multicover gaps, CRT four opposite Ferrers slots, cubic parity/tournament 3+1. Pure math.

Let n>=3 arbitrary, D⊂Z/n of size k>=2, and assume differences generate Z/n (connected bipartite offset graph). Put E=#even offsets, O=#odd offsets when n even. Then
τ(G_D)=kn M² for odd n,
τ(G_D)=kn E O M² for even n,
for positive integer M. This removes primality from pass201's order theorem.

Proof: Fourier matrix-tree formula τ=(k/n)Π_(t=1)^(n-1)(k²-|a_t|²). For each divisor d>2 of n group primitive dth-root terms; pair complex conjugates, obtaining square of the real cyclotomic norm of α_d=k²−|Σ_D ζ_d^x|². Since α_d=Σ_(x<y) |1−ζ_d^(x−y)|², it is divisible as a REAL algebraic integer by (1−ζ_d)(1−ζ_d^-1), using geometric sums termwise. That denominator factor's real norm is Φ_d(1). Product of Φ_d(1) over all d>1|n equals n, by evaluating (X^n−1)/(X−1) at1. For odd n all factors are paired, giving τ=kn M². For even n omit d2 (Φ2(1)=2), so paired norm product is (n/2)M. The unpaired root -1 contributes k²−(E−O)²=4EO, giving the second formula. Connectedness implies E,O>0 in even case.

Tame Smith extension (each ℓ not dividing n): Z_ℓ[X]/(X^n−1) is product of unramified factors. The 2×2 block per root has the same profile as its inverse root, and a self-inverse orbit not rooted at ±1 has even degree. Thus all those elementary divisors pair. The trivial root contributes cyclic k. Odd n has no other unpaired root, so the ℓ-primary group is (C_k)_ℓ⊕B_ℓ⊕B_ℓ. Even n has -1 as a second unpaired root; since ℓ is odd, sum/difference diagonalization of its 2×2 block is unimodular over Z_ℓ and yields cyclic factors 2E,2O, i.e. E,O at the ℓ-part. Therefore K_ℓ ≅(C_k⊕C_E⊕C_O)_ℓ⊕B_ℓ² (direct sum notation for the square). Wild primes dividing n require a separate carry analysis; no full group doubling asserted there.

The parity split is an actual unpaired character with two named sign shores, rather than a coincidental extra factor. This blends the earlier odd/even tournament metagraph and the user's halved abstract triple with cyclotomic comparison data, complementing Shannon's recent alternating kernel-budget formula.
