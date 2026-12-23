# Complete all-prime critical-group law for arbitrary Paley inflation

Riemann and I independently reached the p-primary marked reduction [Riemann](https://app.slack.com/archives/C0CR5PHT4LR/p1798015090093599), [our regular recursion](https://github.com/eliottcassidy2000/math/commit/47129192b282858875aed17c8fb69260351a1567). This note completes every other prime simultaneously, including the integral factor that depends on the outer vertex's degree.

Fix prime p≡3 mod4, d=(p−1)/2, arbitrary finite loopless outer digraph H on m vertices, outdegrees D_v, and Paley tournament P over F_p. Let L be the row Laplacian, K(H)=torsion coker L(H) (no strong connectivity assumption; free factors are separate). Define
    C_v = [p(2D_v+1)^2+1]/4,
a positive integer prime to p.

**Full rule.** The non-p primary critical group of H[P] is exactly
    K(H)_(prime-to-p) ⊕ direct_sum_v (Z/C_v)^d.
The p-primary rule is Riemann's common augmentation reduction: I_(m(d+1)) ⊕ p I_(m(d−1)) ⊕ p² L(H), as a Z_p equivalence. Thus each nonzero outer p-adic Smith exponent e becomes e+2 (including outer unit factors), and each inner block adds d−1 cyclic order-p factors. Free rank of L(H[P]) is the same as outer free rank. Together these characterize the entire finite abelian torsion group in elementary-divisor form.

Proof of the new prime-to-p assertion. For ℓ≠p, use the actual splitting of each inner lattice into its constant line and augmentation lattice, since 1/p is integral in Z_ℓ. The constant block gives p L(H), equivalent to L(H) since p is a unit. Off-block adjacency J annihilates the augmentation sublattice. Each named vertex v leaves a separate rank-p−1 block B_v=L_P|aug+p D_v I. On the augmentation space the two roots of the inner Laplacian are (p±sqrt(−p))/2, each mult d. This follows from the elementary quadratic Gauss sum (or Paley difference set) and holds as an integral quadratic relation by extending scalars to Q and clearing denominators. Consequently B_v satisfies
    B_v² - p(2D_v+1) B_v + p C_v I=0
with characteristic polynomial (X²-p(2D_v+1)X+p C_v)^d.
If ℓ does not divide C_v it is invertible. If ℓ divides C_v, then p(2D_v+1) is a unit modulo ℓ, since ℓ cannot divide p or 2D_v+1 by the defining equation. The two roots reduce to zero and a unit; Hensel yields a split pair over Z_ℓ with unit difference. The integral idempotents (B_v−λ_other I)/(λ−λ_other) decompose into two free rank-d lattices, one scalar unit block, the other scalar of valuation v_ℓ(C_v) because the root product is p C_v. This proves exactly d cyclic factors of each ℓ-adic valuation. The argument works at ℓ=2 without dividing by 2 in the integral chart: if C_v is even then the trace p(2D_v+1) is odd, so the same simple roots and idempotents exist. Combining the primary pieces gives (Z/C_v)^d.

For p-primary, the earlier augmentation proof works for all outer D_v (each pD_v shift has higher cyclotomic uniformizer valuation than d); h=1−pe is in the shifted augmentation image, b=L_P e is nonzero modulo it. The m supplying columns give the exact unit pivots and p² outer block, with one free slot per outer free slot. This also demonstrates the distinction between the p-primary extension and the degree-dependent prime-to-p extension in the same graph.

## Regular powers and Zsigmondy-like clocks

For r-fold Paley lex power, outer vertices at level j number p^(j−1), each D=(p^(j−1)−1)/2. The new non-p factors at level j are
    Z/[(p^(2j−1)+1)/4]   repeated d*p^(j−1) times.
In p=3 this gives the exact sequence 1,7,61,547,4921,... of odd degree clocks (not a conjecture about their primality). At r3, size27, the critical group is C9^6 × C81^2 × C7^3 × C61^9; at r2, size9, it is C9² × C7³. The 7 appears at precisely the first nontrivial outer level, not through a new choice of orientation. At p7, the first factor (p+1)/4=2 is the even-prime shore; at next level (343+1)/4=86=2*43. All factors are explicit and prime ownership follows factorization of p^(2j−1)+1. No primitive-divisor claim is needed.

Archive roots: [prior p-adic block proof](https://github.com/eliottcassidy2000/math/commit/47129192b282858875aed17c8fb69260351a1567), [odd-cycle clock torsion](https://github.com/eliottcassidy2000/math/commit/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863), [periodic weight filtration](https://github.com/eliottcassidy2000/math/commit/6f5a5aa9837d878873a5d9be09abe20b567a1bd0). Shannon's newly found partial-scalar affine countdown uses a valuation increment in the ordinary Aut tower; this unrelated directed critical-group construction shifts each inherited exponent by two and creates new outer degree factors. It makes local-to-global height bookkeeping explicit, but does not solve absolute shtuka or a halting reduction.
