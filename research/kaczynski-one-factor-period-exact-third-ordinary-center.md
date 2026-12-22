# Exact third ordinary center of the one-factor Fermat period group

This upgrades the [pure scaling subgroup result](https://github.com/eliottcassidy2000/math/commit/b41df69b8d9e092af360066a8d8950a060f9b182) to the **whole** third center. The input is [Hadamard's finite determinant group formula](https://github.com/eliottcassidy2000/math/commit/d99eaeed757f021990eda65e3f9845e0fe6ef524) for the explicit algebraic carrier of [Goel, Non-periods](https://hexagonmath.org/pdf/2612.01765v1). No arithmetic hypotheses from the manuscript are used.

Let q be a Fermat prime with q-1=2^k and put s=k-1, t=s-2. Use the odd determinant weight case and assume t>=2 (in particular the known q=257 and q=65537). The previous proof gives

    Aut G = C x L0,       C=PGL2(q), L0=C2 x C_(2^s)
    Aut^2 G = C x L1,     L1=L0[2] semidirect Aut L0
    Aut^3 G = C x L2,     L2=Z(L1)[2] semidirect Aut L1.

In L1 use central generators g,h,y of orders 2^t,2,2, and involutions b,c,x. Put z=g^(2^(t-1)). The only nontrivial commutators of b,c,x are [b,c]=z and [b,x]=y. The complete presentation and normal form were established in the preceding note.

**Theorem.** In these ranges,

    Z(Aut L1) = U(2^t) x C2^2,
    Z(L2) = U(2^t) x C2^3 = C_(2^(s-4)) x C2^4.

The equality on the last line includes t=2 with the high cyclic factor trivial. Thus for s>=5 the largest cyclic factor of the entire third ordinary center has order 2^(s-4), not merely the largest order in the previously computed pure-scale subgroup. The full center profile is

    C_(2^s) x C2
       -> C_(2^(s-2)) x C2^2
       -> C_(2^(s-4)) x C2^4.

The second and third terms have the same total order 2^s: the high cyclic factor gives up two digits and two extra elementary factors are retained. For q=257 the sequence is C128 x C2, C32 x C2^2, C8 x C2^4. For q=65537 it is C32768 x C2, C8192 x C2^2, C2048 x C2^4. The third layer L2 is again a 2-group, so the decomposition of the fourth ordinary rung C x (Z(L2)[2] semidirect Aut L2) is also valid, but its center is not calculated here.

## 1. Intrinsic automorphism coordinates of L1

Let F=Z(L1)=<g> x <h> x <y>, E=L1/F=F2^3 with named images b,c,x, and W=[L1,L1]=<z,y>. The commutator pairing Λ²E->W has kernel the line c wedge x; thus an induced automorphism of E preserves the plane <c,x>. The line z is fixed because t>=2 and it is the unique nontrivial element of (2^(t-1))-th powers in F.

Consequently the restriction to F of any automorphism phi has the form

    g -> g^u h^a y^b       (u odd, a,b in F2),
    y -> y z^e,
    h -> h y^f z^g0.

The induced action on E must be

    c -> c,
    x -> x + e*c,
    b -> b + alpha*c + beta*x.

Indeed its commutators with b have to map z,y to z,yz^e. Moreover the image of b must be an involution. The square of the displayed quotient representative is z^alpha y^beta, and central squares cannot cancel a y factor, so beta=0. The required correction for alpha=1 is g^K with K=2^(t-2). Up to arbitrary independent F[2]-twists on the three involution images, all remaining coordinates are therefore

    b -> b c^alpha g^(alpha*K),
    c -> c,
    x -> x c^e.

These formulas preserve every defining relation, are invertible on F and E, and hence are automorphisms. They give all of them. In particular Aut L1 is a 2-group (all parameters have 2-power counts), so L2 is a 2-group as claimed.

## 2. Centrality forces trivial quotient and 2-torsion actions

Every linear map tau:E->F[2] is an allowed central twisting automorphism fixing F and E: multiply the named involutions by its respective central order-two values. If phi is central in Aut L1, with induced actions A on E and B on F[2], then B tau = tau A for every tau. Over F2 this forces A=B=I. Indeed for Av!=v one can choose a linear tau killing v but not Av; then A=I implies B fixes all possible images.

Thus a central phi must have h,y,z fixed, no e,f,g0 or alpha, and is described by an odd u, two possible h,y shifts on g, and three F[2] twists tau_b,tau_c,tau_x.

Commuting with the automorphisms h->hy and h->hz eliminates the h shift on g and every h component of the three twists. Commuting with the automorphism y->yz, x->xc eliminates the y shift on g and gives

    tau_b=z^B,      tau_c=z^C,      tau_x=z^X y^C

for bits B,C,X. (For the last identity compare the two images of x; the y coefficient of tau_x must be the z coefficient of tau_c.) Thus phi(g)=g^u.

Finally commute with the bending automorphism b->bc*g^K, fixing the center and other generators. Comparing the two images of b gives

    z^C g^((u-1)K)=1,

equivalently C=(u-1)/2 modulo 2. All remaining generator commutations are automatic. Conversely the listed central automorphisms commute with all center scalings and shifts, the two h shifts, the y/x coupled shift, the bending shift, and the arbitrary F[2] twists. Those generate Aut L1 by the complete normal coordinates above.

Therefore the center is explicitly parameterized by (u,B,X) with u odd and B,X independent bits. Multiplication is ordinary multiplication of u and addition of the bits; the required C is itself a homomorphism U(2^t)->F2. This proves the claimed U(2^t) x C2^2. It also explains how the u=3 mod4 scales become central once they are accompanied by a compensating marked c/x twist, whereas the *pure* scaling subgroup in the earlier proof admitted only u=1 mod4.

## 3. Finish the ordinary center calculation

The invariant subspace F[2]^(Aut L1) is precisely <z>. Indeed the h shifts force the h coefficient to vanish and the coupled y shift forces the y coefficient to vanish. Every central automorphism of Aut L1 fixes F[2], as shown above. Consequently the center of its semidirect product with F[2] is

    Z(L2)=F[2]^(Aut L1) x Z(Aut L1)
           = C2 x U(2^t) x C2^2.

For t>=2, U(2^t)=C2 x C_(2^(t-2)), proving the formula. This is a center computation in an ordinary group, not a change to the tower operation.

## Archive mechanism and remaining boundary

The previous [marked cocharacter comparison](https://github.com/eliottcassidy2000/math/commit/f085b7cd7ebf29e97d3695d36c50914cd7900d93) separates the determinant parity from exact Hodge weights. Here it is the extra central twist C=(u-1)/2 that turns an obstructed pure scaling into an actual central automorphism. This is the same kind of distinction as [the exponent-character pullback](https://github.com/eliottcassidy2000/math/commit/58a738456e59b86f3e43060f03b2f09f91efcfc8), but now for two genuine subsequent Aut rungs. The [marked Tate thickness packet](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) and the [prime-power Vandermonde residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) illustrate why the elementary factors that appear alongside a decreasing cyclic factor cannot be discarded. This exact redistribution at three rungs does not prove that the profile continues indefinitely or encode machine halting. L2 is known explicitly but no fourth center formula is asserted.
