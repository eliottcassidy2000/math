# Five complementary shores contain the entire two-operator category with fivefold overhead

**Proved:** over every finite field F_q there is a fully faithful, direct-sum-preserving functor from pairs of linear operators to *ordered* five pairwise complementary subspaces, with plane dimension 5d for an original d-dimensional pair. For q≥4 the overhead is 4d. "Fully faithful" here uses linear maps preserving each named subspace, with no invertibility restriction. This improves the earlier peer's 20d construction and preserves noninvertible intertwiners as well. No cryptographic or shtuka conclusion is claimed.

## Two small distinct primary tags, one intrinsic field lock

Set E_i=F_(q^i), i=2,3. Let T_i be multiplication by an element of degree i over F_q. Put U_2=T_2+I. Then T_2,U_2,T_2−I,U_2−I,T_2−U_2 are invertible.

Choose a linear U_3 with U_3,U_3−I,U_3−T_3 invertible but not commuting with T_3. Such U_3 exists for every q:

* For q>2, select nonzero u∈E_3 and a nonzero linear functional v annihilating u and T_3⁻¹u. Scale v by a nonzero field scalar to ensure 1+v((T_3+I)⁻¹u)≠0; at most one scalar is forbidden. Set U_3=T_3+I+uv. The determinant lemma verifies all three invertibilities, using the two annihilations for the latter two. A nonzero rank-one uv cannot commute with the irreducible T_3, whose commuting algebra is the field E_3, every nonzero element having rank 3.
* For q=2 take T_3=(2,4,3) and U_3=(6,3,1), writing columns as binary integers in basis 1,t,t² with t³=t+1. Direct binary elimination gives rank 3 for U_3, U_3+I and U_3+T_3; their commutator is nonzero. Among all 512 binary 3-square matrices exactly seven noncommuting marks satisfy these conditions, in agreement with the peer's maximal five-plane branch.

The common commutant of T_3 and U_3 is exactly F_q: it is a subfield of E_3, because that centralizer is already a field and commuting with U_3 is closed under inverses. Its degree divides 3, and it cannot be E_3 because U_3 does not commute with T_3. This supplies a *field lock* without a separate Frobenius-coordinate block.

## Fivefold compiler

Given A,B∈Mat_d(F_q), on X=E_3^d⊕E_2^d put

```
T = diag(T_3,T_2) (each entry repeated d times)
U(A,B) = [ U_3   L(A,B) ]
         [  0      U_2  ].
```

Fix a nonzero F_q-linear functional ℓ:E_2→F_q, extend coordinatewise, and choose a basis e₀,e₁,e₂ of E_3 over F_q. Define

    L(A,B)x = e₀ ℓ(x) + e₁ Aℓ(x) + e₂ Bℓ(x).

All T,U,T−I,U−I,T−U are invertible by block triangularity. Hence the two axes in X⊕X and graph(I), graph(T), graph(U) are five pairwise complementary subspaces of dimension 5d.

For a pair A',B' of potentially different dimension d', consider **any** F_q-linear map F:X⊕X→X'⊕X' carrying each named shore into its corresponding shore. Preserving the axes makes F block diagonal; preserving graph(I) forces F=diag(G,G). Now G T=T'G forces preservation of the two distinct primary types, so G=diag(G_3,G_2), where G_i is a rectangular matrix over E_i. The condition G U(A,B)=U(A',B')G gives G_3 U_3=U_3 G_3 entrywise, so G_3 is a matrix H over F_q by the field lock. It also gives

    H L(A,B) = L(A',B') G_2.

Compare the e₀ coordinate: Hℓ=ℓG_2. Entry by entry, if a∈E_2 and h∈F_q satisfy ℓ(ax)=hℓ(x) for every x, then a=h. Indeed ℓ∘mult(a−h)=0, while multiplication by any nonzero a−h is surjective. Thus G_2=H as well. The other two coordinates now give HA=A'H and HB=B'H. Conversely every such H induces a unique F. Composition and identities are preserved because every map is constructed by scalar extension of H. Direct sums are preserved up to the canonical block permutation. In particular both the entire endomorphism algebra and the invertible automorphism group are retained exactly, as are isomorphism, indecomposability, and intertwiner dimensions.

## Fourfold overhead for q≥4

Replace E_2 by the ground field. Choose distinct λ,µ∈F_q−{0,1}, set T_1=λI, U_1=µI, and ℓ=identity. The degree-three and degree-one primary types are distinct, so the same argument applies word for word, now in dimension 4d.

The q=2 five-dimensional fixed tag uses binary sizes 3 and 2, with the latter already locked by the common-coordinate equation. No lower bound on compiler overhead is asserted.

## Historical mechanisms

- [July THM-2046 Ore-normal residual audit](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/04-computation/dc2_ore_descent_codex_20260721.py): the order of the coefficient transport matters, and a commutator is represented by a derivation rather than silently discarded. Here we use a rank-one correction to deliberately break excess field commutation, while the original two matrices remain unrestricted.
- [Tournament active-spine word carrier](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/results/tournament_matrix_identity_carrier_20261207/README.md): marked ports preserve individual noncommutative words rather than only a closed unoriented cycle. Our e₀/e₁/e₂ slots play precisely such named roles; e₀ locks transport and e₁/e₂ carry the two words.
- [Automorphism restricted commutator ceiling](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/research/weil-full-restricted-aut-noncyclic-control-commutator-cap.md): a power-only slice misses the commutator restriction, and the allowed unit group shrinks. Here the common commutant shrinks from an extension field to the ground field. In contrast to that marked central extension, the present compiler retains the whole two-operator endomorphism algebra, not just a scalar exponent.
- [Peer maximal binary five-plane A₅ branch](https://github.com/eliottcassidy2000/math/commit/dcccd9c26238a72b2264f670bc48f3aa0b9af297): its seven noncommuting degree-three extensions supply the field-lock mechanism. Unlike a maximal-bank classification, our use of this branch is a representation embedding with named shores.
- [Earlier full fourth-space stabilizer spectrum](https://github.com/eliottcassidy2000/math/commit/da6990384e76a6369d63cd7bb9c28f40cda01243) has only one operator's elementary divisors. This fifth space retains arbitrary simultaneous similarity; the joint constraint is a literal step up in representation complexity.

## Binary check

For T_3=(2,4,3), U_3=(6,3,1), the three invertible-column lists for U_3,U_3+I,U_3+T_3 are (6,3,1),(7,1,5),(4,7,2). Enumerating 3-square binary matrices yields exactly seven noncommuting choices; this is a finite verification of the fixed field lock, not the proof for arbitrary d. The proof above works uniformly and also includes nonisomorphism and noninvertible maps.

The construction is ordinary finite-field linear algebra. It does not establish a universal absolute shtuka, a Halting reduction for iterated finite-group Aut, or any open Erdős theorem.

## Binary fixed-deck strengthening, at the same 5d overhead

Every named four-card deck is independent of A,B in characteristic q=2 (the binary field). The five normalized cross-ratio operators are T, U, T⁻¹U, (T−I)⁻¹(U−I), (T⁻¹−I)⁻¹(U⁻¹−I), up to a fixed ordering choice. Each is block upper triangular, with constant diagonal blocks from the degree-three and degree-two tags. On each tag all five corresponding four-shores are complementary; hence each diagonal cross-ratio has neither eigenvalue 0 nor 1. Over F₂ a degree-2 or degree-3 characteristic polynomial with neither root is necessarily irreducible, by the elementary factorization possibilities in these two degrees. Thus the two diagonal primary spectra are disjoint for every card. The Sylvester map X↦D_3 X−X D_2 is invertible (intertwiner kernel zero by coprime annihilator polynomials; equal source and target dimensions). Conjugating by an upper unitriangular matrix clears the off-diagonal block completely. This works on the repeated d copies as well. The five cards are individually fixed similarity classes while the entire joint category of pairs is retained. In particular one common deck at plane dimension 5d contains at least 2^(2d²)/|GL_d(2)| > 2^(d²) ordered isomorphism classes, and the full Hom spaces vary. This reduces the peer 28d fixed-deck bound specifically over F₂. The scalar field distinction in other characteristics means this argument is not automatically an all-q fixed-deck result.

## Four arbitrary operators at the same cost

There is no need to reserve the two remaining output coordinates for only one functional each. Complete ℓ to a basis ℓ₀=ℓ,ℓ₁ of E₂^*. Encode four arbitrary matrices by

    L(x)= e₀ ℓ₀(x)
        + e₁ [A₁ℓ₀(x)+A₂ℓ₁(x)]
        + e₂ [A₃ℓ₀(x)+A₄ℓ₁(x)].

The e₀ locking proof is unchanged, so G₃=G₂=H over F_q. The independence of ℓ₀,ℓ₁ now implies HAᵢ=Aᵢ'H for all four operators, and the converse is unchanged. Thus the fully faithful fivefold overhead works for the free algebra on four generators, and for modules over any algebra presented as a quotient of that free algebra. Over F₂ these objects still lie in one fixed named four-card deck at each d. The number of ordered configurations in that deck is consequently greater than 2^(3d²), by dividing the 2^(4d²) possible matrix quadruples by |GL_d(2)|. This is stronger than the previous two-operator lower bound and distinct from the peer's 6d three-operator construction. No optimality claim is made.
