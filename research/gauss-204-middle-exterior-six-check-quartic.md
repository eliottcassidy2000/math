# 204 — The six-dimensional middle exterior power needs six fixed linear checks

2026-12-23. This closes the middle case of [Littlewood's light-list boundary note](https://github.com/eliottcassidy2000/math/commit/2161bc62508585f57690824dba3d0561abd294e1). The theorem is independent of the label-code construction and holds over **every finite field**, not just F2.

## Theorem

For a finite field F_q and V=F_q^6, the minimum dimension m of a linear map B: Λ³V → F_q^m whose kernel contains no nonzero decomposable vector is exactly 6.

In the source 204 model, the binary degree-two moment syndrome at its first ambiguous list size four can be repaired by six fixed linear degree-three checks, and five cannot suffice. This is the full-window uniqueness subproblem, not the source's entire testability bound.

### Proof of lower bound

Suppose such B exists into a five-dimensional W (pad with zero coordinates if m<5). Write B(x,y,z) for its alternating trilinear realization.

Fix any nonzero x. For each projective point [y] of V/<x>, the map z↦B(x,y,z) has kernel exactly <x,y>, hence rank four. Its image has exactly one annihilating projective character [l] in P(W*). There are exactly as many projective [y] as projective [l], namely (q^5−1)/(q−1).

For each l not zero, the scalar 3-form A=lB gives an alternating bilinear form A(x,−,−) on the five-dimensional quotient. Its radical has at least one projective point because alternating forms have even rank. That radical's projective points are exactly the [y] assigned to [l]. By the preceding equal count, each radical has exactly one projective point. Thus for *every* nonzero x and *every* nonzero l, contraction i_x A has rank four on V and a two-dimensional radical.

We show an elementary quartic polynomial detects this simultaneous property.

Choose a fixed volume form Ω on V and define K_A: V→V by

    i_{K_A(x)} Ω = (i_x A) ∧ A.

The entries of K_A are homogeneous quadratics in the coefficients of A. Fix x≠0 once and for all, and choose a fixed linear functional t with t(x)=1. Define P(A)=t(K_A² x), a homogeneous polynomial of degree four.

If A satisfies the simultaneous rank-four condition, choose y independent of x in the radical of i_x A. Then A(x,y,−)=0. Extend x,y to a basis and let X,Y denote their dual coordinate forms. On the complementary 4-space write

    A = X∧β + Y∧δ + γ,

where β,δ are alternating 2-forms and γ is a 3-form on that space. The contractions by sx+uy restrict precisely to sβ+uδ, which must be nonsingular for every projective [s:u]. Fix a volume form ω on the 4-space, write a=Pf(β), b=Pf(δ), and β∧δ=cω, using the Pfaffian normalized by ω. The polynomial Pf(sβ+uδ)=a s²+c su+b u² has no projective zero over F_q. It is irreducible and separable because finite fields are perfect, so its discriminant c²−4ab is nonzero (including characteristic two).

With volume Ω'=X∧Y∧ω, expansion of the defining wedge gives

    K_A(x)=c x−2a y,   K_A(y)=2b x−c y.

Indeed β²=2aω and δ²=2bω, with these identities valid also in characteristic two, and terms containing γ vanish on the 4-space. Consequently K_A² x=(c²−4ab)x in this volume normalization. Using the original Ω merely multiplies this eigenvalue by a nonzero square. Hence P(A)≠0.

Now P(lB) is a polynomial of degree at most four in the five coefficients of l. It is zero at l=0 and nonzero at every other l by the assumed B. This contradicts Chevalley–Warning: the number of its zeros must be divisible by the characteristic. For completeness, summing 1−P(lB)^(q−1) over F_q^5 gives the zero count in F_q. Every monomial of the second summand has total degree less than 5(q−1), so some variable has degree less than q−1 and its sum over the field vanishes. The constant first summand also sums to zero. Thus the count cannot be one.

### Upper bound

Identify V with F_(q^6). The Moore determinant det(v_j^(q^i)) for i=0,1,2 and j=1,2,3 is alternating F_q-multilinear, with values in F_(q^6). A vanishing determinant on independent v_j would give a nonzero q-linearized polynomial of degree at most q² vanishing on their q³-element span, impossible. Thus its six field coordinates achieve the bound.

## Binary consequence and why pairwise checks cannot see it

On 64 positions with the full degree-two moment syndrome, two different four-point explanations differ by an affine 3-flat. The twenty degree-three monomial moments of that difference form its Plücker vector. Named fixed readings require all twenty (coordinate flats). Arbitrary fixed XOR readings require six by the theorem. A syndrome-dependent bank requires at most four by Littlewood's classification (parallel 2-flat cosets require four; nonflat pair requires one).

The hidden defect is not a simple count of candidate wedges. It is the failure to meet the exact radical partition for every character and every base point simultaneously. Every putative five-check bank needs a common frame of nonsingular symplectic pencils. Their quartic discriminant necessarily vanishes somewhere.

## Source and joins

Read source [204](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy), intro, construction, idea and light-window mechanisms; no formal build. The actual source uses local moment ranks and two-sided transport with odd-order torus symmetry. This theorem isolates a precise binary full-window measurement ingredient before the transport.

Hardy's [prime-primary affine holonomy](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-crypto-141-affine-primary-holonomy-denominators.md) uses an invertible pencil T+yI to control all fibres; here the necessary rank-four pencils produce an irreducible quadratic and the degree-four zero-count obstruction couples all fibres. One pencil can succeed but a family of five character directions cannot.

Three historical roots independently sampled:
- [March 8 k-uniform hypergraph divisor-signature enumeration](https://github.com/eliottcassidy2000/math/commit/c98cc60c47fe471b7a692de3183ab8fccfbaf6cb): triples versus quadruples are exterior indexing levels; the same six-label set gives twenty complementary triples, naturally paired into ten, while the obstruction uses four-degree polynomial cancellation, not a Burnside orbit count.
- [December 6 Petersen pentagon friezes and Berggren return](https://github.com/eliottcassidy2000/math/commit/31b2eb1caf1e510da80d2477b06b557cd2888118): two opposite pentagon rims share a duad carrier. Here two rank-four symplectic forms share a complementary carrier and the discriminant decides whether all mixtures survive. This is a precise local-pencil analogue rather than a Moore-graph proof.
- [March 15 helix/Zeckendorf eigenvectors](https://github.com/eliottcassidy2000/math/commit/4f7305781218386182a680f7e11c0bd2b45408a9): the transfer characteristic polynomial encodes the next growth step, whereas our characteristic pencil encodes the existence of every legal extension. Over finite fields requiring an irreducible quadratic in each chart is stronger than checking eigenvalues one by one.

No claim of solving Gilbreath, Chan–Pak, or absolute shtuka. The finite-field exterior compression threshold is proved for (n,k)=(6,3).
