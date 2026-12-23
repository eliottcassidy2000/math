# The genus-13 Pollock cover is isogenous to elliptic factors only

Standalone mathematics pass 000063 (manifest reduction toolkit; source methods excluded). Extends the preceding five-factor Jacobian decomposition, with no cryptanalytic application.

## Theorem
The remaining abelian surface D in
 Jac(C) ~ E_1 × D² × E_2² × E_3² × E_4⁴
splits over the finite base field into two elliptic factors (not necessarily nonisogenous). Hence all thirteen elliptic dimensions of the Pollock splitting cover are accounted for over each F_p, p≥5, a≠0. Moreover E_3 has an explicit constant isomorphism class, independent of a. These are arithmetic geometric statements for the target family, not a global Pollock representation theorem.

## Explicit E_3 from the short/long quadratic layer
Take the subgroup consisting of one A transposition and the alternating subgroup of B. Its invariant field is the A-root curve with an adjoined square root of disc(B). By the representation census, its H¹ consists of exactly v_A⊗1 and v_A⊗s_B multiplicity spaces, so its Jacobian is E_2×E_3 up to isogeny. On the A-root curve
 t²=−a³(4R³+36R²−12R+1)/(27R³).
The B discriminant is a³(6R−1)²/R³ (substitute c=−(6R−1)²/R³ into disc B=−a³c). Adjoining its square root is therefore equivalent to adjoining U with U²=aR. Set Y=tU³. The genus-two curve becomes
 Y²=−(a³/27)(4U⁶+36aU⁴−12a²U²+a³).
The involution (U,Y)→(−U,−Y) has quotient exactly E_2 via R=U²/a, t=Y/U³. Its product with the hyperelliptic involution, (U,Y)→(−U,Y), has elliptic quotient
 E_3: Y²=−(a³/27)(4Z³+36a Z²−12a²Z+a³).
The two quotients split the genus-two Jacobian, as can be verified by their independent pulled-back one-forms. Rescale Z=az and Y=a³ y; then E_3 is the fixed curve y²=−(4z³+36z²−12z+1)/27. Nonzero discriminant follows from the distinct roots of the corresponding cubic (only p=2,3 are exceptional). Thus E_3 is not just a formal rank-two factor.

## Splitting the last abelian surface
Use the subgroup A_3 in the A factor and a transposition in the B factor. Its field is the B-root U with sqrt disc(A) adjoined:
 t=U³+aU, disc A is proportional to −27(27t²+4a³)(27t²+36a³)/a⁶.
The representation multiplicities show its genus-three Jacobian is E_1×D: precisely s_A⊗1 (dimension2 in H¹) and s_A⊗v_B (dimension4). The identity
 27(U³+aU)²+4a³=(3U²+a)²(3U²+4a)
gives the smooth genus-three model
 C_3: Y²=−27(3U²+4a)[27(U³+aU)²+36a³].
All roots are simple: the first quadratic and the sextic correspond to disjoint branch values, and the latter cannot have derivative zero at its roots because ±3F(c) is not a critical value of F itself. It is an even degree-eight polynomial. Its two involutions (U,Y)→(−U,±Y) give quotient curves of genera one and two:
 C_+: Y²=−27(3Z+4a)[27Z(Z+a)²+36a³],
 C_−: W²=−27Z(3Z+4a)[27Z(Z+a)²+36a³],
where Z=U², W=UY. Both are smooth (nonzero distinct branch roots). Their Jacobians split Jac(C_3), by the invariant and anti-invariant spaces on H¹. The map to E_1 is t=U³+aU, Y_1=(3U²+a)Y. On E_1 the differential dt/Y_1 pulls back to dU/Y, which is anti-invariant under (U,Y)→(−U,Y). Thus E_1 lies in the genus-two factor Jac(C_−), not the elliptic C_+. By Poincaré complete reducibility over the base finite field (take the induced polarization complement to the image of E_1), Jac(C_−) is isogenous to E_1×E_5 for another elliptic E_5. Consequently D is isogenous to Jac(C_+)×E_5 by the representation decomposition (or cancellation in the semisimple isogeny category).

This proof identifies five of the six named elliptic factors by an explicit equation or complement; E_4 remains the rank-two factor of v_A⊗v_B and its explicit Weierstrass equation is not yet identified. No assertion about simplicity or pairwise distinction is needed. The full isogeny decomposition now contains E_1 once, C_+ twice, E_5 twice, E_2 twice, E_3 twice, E_4 four times.

## Crosslinks
The archived 24-phase Prym non-product polarization is directly relevant: the genus-two layer splits by involutions, but its principal polarization need not split as a direct product. The signed two-shore Bott gluing distinguishes the two involutions (+Y and −Y), and the prior 3↔5 solid-symmetry split has a genuine genus-three→one+two→one+one+one counterpart. The recent 36-element S3×S3 line monodromy has yielded a complete elliptic isogeny decomposition, much stronger than just finite point-count tables. Littlewood's finite graph traces become six elliptic registers after this split, with appropriate multiplicities. This is local arithmetic over all good finite fields, not BSD or absolute shtuka existence.

Preceding representation proof https://github.com/eliottcassidy2000/math/commit/0eda0ff6710535b923d25387eba76cb7d4980867 .
