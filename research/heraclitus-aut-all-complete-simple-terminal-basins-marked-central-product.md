# Every complete finite simple Aut terminal has a decidable basin

Let S be a nonabelian finite simple complete group, with **no assumption on its Schur multiplier**. For a finite seed G, put U=Z∞(G), the last term of the upper central series. If G/U is not isomorphic to S, reject. Otherwise let L=γ∞(G) be its nilpotent residual and D=L∩U. Form the *pointwise* marked automorphism group B=Aut(U)_(D). Then

    Aut(G) ≅ S × B,
    G eventually hits S iff B eventually hits 1.

The latter test is decidable: B must be cyclic; apply the cyclic-unit totient test of [Erdős](https://github.com/eliottcassidy2000/math/blob/d627b96ef86db98f157a5c3d8d748d217ee4b951/research/erdos-aut-trivial-terminal-full-predecessor-tree.md). If G is already S its depth is zero; otherwise the depth is one plus the first-hit depth for B. In particular no fixed finite menu of complete simple groups (even with 1 included) is a possible accepting terminal set for a halting compiler of complete finite tables.

## Necessity of the first test, including nilpotent entry

Use [Riemann's canonical subquotient](https://github.com/eliottcassidy2000/math/blob/82b2f09d014745334feb8a9b403bdb2595933397/research/riemann-tower-fixed-terminal-hypercentral-quotient-saturation.md). For A=Aut(G) and I=Inn(G), G/Z∞(G) is the quotient of the normal image I Z∞(A)/Z∞(A) by that image's own hypercenter. Thus backwards from a simple S the quotient at any previous rung is 1 or S (if it becomes 1, all earlier ones are 1). Here quotient 1 means nilpotent.

Suppose P is the last nilpotent rung before a rung H with H/Z∞(H)=S. By [Euclid's perfect-core lemma](https://github.com/eliottcassidy2000/math/blob/4b7b9ae3f12b4fd58bbe4f7499dd2ba748278b3f/research/euclid-aut-saturated-perfect-hypercentral-quotient-splits.md), its characteristic perfect residual E surjects onto S and commutes with Z∞(H). The normal nilpotent Inn(P) projects trivially to S, hence is in Z∞(H). Thus E lies in the central automorphisms of P. It is normal there (it is characteristic in H), and S is a composition factor of E, hence of the central automorphism group. This uses a normal subgroup, not an arbitrary subgroup of a linear group.

By [Hardy's ring argument](https://github.com/eliottcassidy2000/math/blob/173aabf25b764d45bff86fdcc6b0b2a0f6143923/research/hardy-mathieu-terminal-no-nilpotent-entry.md), only nonabelian simple PSL factors can occur in central automorphism groups: represent them via the adjoint ring Hom(P,Z(P)), adjoin 1, and pass through the nilpotent Jacobson radical to a product of general linear groups. But no nonabelian simple PSL is complete. [Steinberg's automorphism theorem](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/automorphisms-of-finite-linear-groups/16023F257E0F21D57873B1450E9F15E4) gives a noninner inverse transpose in dimension ≥3, a noninner diagonal automorphism in dimension 2 over odd fields, and a nontrivial field class in dimension 2 over even fields of size ≥4. The remaining dimension-two cases are not nonabelian simple. This forbids nilpotent entry without assuming the first nonnilpotent rung is split.

## Exact mark and the first step

Euclid's lemma gives G=LU, [L,U]=1, L perfect and D=Z(L). An automorphism of L acting trivially on L/D has the form x↦x f(x) with f:L→D a homomorphism; f is trivial by perfection. Since Aut(S)=Inn(S), and each inner on S lifts by conjugating with a representative in L, Aut(L)=Inn(L)≅S. In particular these automorphisms fix D pointwise.

Both L and U are characteristic. Restriction identifies Aut(G) with pairs of automorphisms of L and U agreeing on D: the inverse sends lu to the product of the two images, well-defined by agreement on the common central subgroup. Hence it is exactly S×Aut(U)_(D). At later rungs the product stays split: in S×X the displayed S is characteristic for the rungs under consideration when X is nilpotent; more generally for the basin necessity, if a later X is nonnilpotent, then Q(S×X)=S×Q(X) cannot be S. Consequently after the first step a tower in the basin has nilpotent X at every rung; S is its stable lower-central subgroup, X the centralizer, so Aut acts on factors independently. Conversely if B reaches 1 then each rung of its tower is cyclic and the product iteration is valid. This proves the equivalence. For trivial multiplier D=1, the seed itself splits and the criterion reduces to [Hadamard's](https://github.com/eliottcassidy2000/math/blob/d922b2dabb41557677be4d885d0c32cd41ed8b42/research/hadamard-aut-complete-simple-terminal-decidable-basins.md).

## A real decorated branch

The [ATLAS Rudvalis data](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/Ru/) give Out(Ru)=1 and multiplier of order 2. Take its perfect double cover L=2.Ru. The seed L has one step to Ru. More strikingly, glue the involution z of Z(L) to the unique involution of C4:
    
    (2.Ru *_{C2} C4)  →  Ru × C2  →  Ru.

The marked pointwise group of C4 is C2, so this is exactly depth two. The seed is directly indecomposable: if it splits, L, as stable perfect residual, has its simple central quotient in one factor, and the other factor is nilpotent and centralizes L. Since U=C4 is abelian and the whole seed equals LU, the other factor must be a central direct factor complementary to a subgroup of C4 containing D=C2. There is no nontrivial such complement. Thus central gluing really changes the first reverse step, but the mark is erased at the very next step. Unlike the Recamán tournament equality gate, this first-step mark is not a retained history register. The acceptance problem for arbitrary nonsimple complete terminals remains open here.


## Sharp two-step limit for directly indecomposable Rudvalis arrivals

Independently, [Littlewood](https://github.com/eliottcassidy2000/math/blob/bec38610eba7ec9014703189bde3d00c3c4edfdc/research/littlewood-aut-all-complete-simple-terminal-basins-decidable.md) obtained the general decidability criterion and a Conway cover example. For Rudvalis the two-step bound above is sharp, with a complete list of directly indecomposable precursors:

    Ru,  2.Ru,  2.Ru *_{C2} C4.

In the basin B is cyclic. Since Inn(U) fixes the central D pointwise and embeds in B, Inn(U) is cyclic, so U is abelian. With D trivial the product splits unless U=1. With D of order two, choose a cyclic coordinate of least exponent a among the nonzero coordinates of the marked involution in the Sylow 2-factor of U. An invertible shear from this coordinate to any other active coordinate of exponent b≥a sends its generator to itself plus 2^(b−a) times the other generator. It therefore adds precisely the other coordinate's involution to the mark. Clearing each active coordinate other than the pivot concentrates the mark in that one factor. All remaining coordinates, including all odd factors, now split off the seed. Direct indecomposability forces U=C_(2^a). Its involution is fixed by every automorphism, and the cyclic-unit test forces a≤2. These two cases were exhibited above. This argument applies without modification to any complete nonabelian simple terminal with Schur multiplier C2.
