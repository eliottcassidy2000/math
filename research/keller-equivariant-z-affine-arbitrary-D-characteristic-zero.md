# Full z-affine equivariant weight ladder with arbitrary third-coordinate polynomial: characteristic-zero classification

2026-12-26. Extends the [normalized z-affine all-weight classification](https://github.com/eliottcassidy2000/each-problem/commit/a9924cc017d76f59204f436e12909501141d42f0) and [weighted quotient determinant](https://github.com/eliottcassidy2000/each-problem/commit/927bda94e616b144f7666425e9186700a0adc127). Work in characteristic zero, over an algebraically closed field (general characteristic-zero field follows by base extension), with integer m≥2. Put s=xy, r=x^m z. Consider the fully z-affine equivariant polynomial ansatz

    F1=z A(s)+y^m B(s),
    F2=y g1(s)+x^(m−1) z G(s),
    F3=x(H(s)−D(s)r),

where A,B,g1,G,H,D are polynomials. Assume det JF=K is a nonzero constant.

**Theorem.** Either D≡0 and F is a polynomial automorphism (explicit triangular elimination below), or D is a nonzero constant, m=2, and F is reduced by a constant z-scaling to the earlier normalized m=2 classification (therefore equivalent to the Alpöge map by the stated scalings and shear). No map in this z-affine equivariant ansatz has a nonconstant D(s). This exhausts the variable coefficient requested in the normalized weight ladder, not higher z-degree, unrestricted Keller maps, JC2 or Weyl-algebra rigidity. Characteristic zero is essential; the earlier positive-characteristic family with m≡2 mod p is not contradicted.

## 1. Rational coefficient equations

Write f=rA+s^m B, g=rG+s g1, h=H−Dr. The quotient determinant identity is

    Jac_(s,r)(hg,h^m f)=−K h^m,                    (1)

equivalently
    h dg∧df + g dh∧df + m f dg∧dh=−K ds∧dr.

At origin A(0),g1(0),H(0) are nonzero because K=−A(0)g1(0)H(0). On h=0 the last identity forces dh≠0 and nonzero residue Wronskian.

Assume first D is not identically zero. In rational coordinates (s,h) define

    a=A/D, b=G/D,
    u=s g1+H b, v=s^m B+H a.

Then quotient coordinates are h(u−h b), h^m(v−h a), and det d(s,h)/d(s,r)=−D. Expand (1) into powers of h; exact equality (with prime=d/ds) yields

    u v'−m u' v=−K/D,                               (2)
    (m+1)a u'−u a'+m v b'−2b v'=0,                  (3)
    2 b a'−(m+1)a b'=0.                             (4)

These are rational identities equivalent to the original polynomial determinant condition by restriction to the dense open chart. Both u,v are nonzero by (2).

If G≡0 then u=s g1 has a simple zero at0 and (3) forces a'/a=(m+1)u'/u. Order at0 gives ord a=m+1, impossible because A(0)≠0 gives ord a=−ord D≤0. Thus G is not identically zero. Define δ=gcd(2,m+1), k=(m+1)/δ, l=2/δ, j=k−l=(m−1)/δ. Unique factorization of rational functions and (4) give nonzero constants α,γ and q∈K(s)^× with

    a=α q^k, b=γ q^l.                              (5)

Indeed 2 ord(a)=(m+1) ord(b) at every finite zero/pole, and k,l are coprime.

## 2. Structure at a root of D: only two pole types can survive locally

Let s0 be a finite root of D of multiplicity d≥1. All orders below are at s0.

First suppose H(s0)≠0. If q is regular at s0 then u,v regular, inconsistent with the pole on RHS of (2). Otherwise q has pole order t>0, and a,b have pole orders kt,lt. Since H is a unit locally, v,u have these same pole orders. The leading coefficient of Wronskian (2) is nonzero, proportional to mlt−kt>0, so RHS pole order d must equal (k+l)t+1. Consequently A=Da and G=Db both vanish at s0. This is impossible: at x=1,y=s0 the entire z-derivative column of F is (A,G,−D)=(0,0,0). Therefore every root of D is also a root of H. In particular D(0)≠0.

Now let D(s0)=H(s0)=0. The whole vertical r-fiber lies on h=0. Its differential dh=(H'−D'r) ds is nowhere zero there by (1); thus D'(s0)=0 and H'(s0)≠0. We have d≥2 and H simple. At this fiber (1) reduces to a nonzero constant times

    g A−m f G = s g1 A−m s^m B G+(1−m)A G r.

It follows A(s0)G(s0)=0 and at least one of them is nonzero. If G(s0)≠0 then b has pole order d, and (5) makes a have pole order (k/l)d>d, contradicting A polynomial. Thus A(s0)≠0, G(s0)=0, and a has pole order d. Let b have pole order L, with d=(m+1)L/2. The function v has pole order d−1 (H simple). If L≥2 then u has pole order L−1. For L≥3, the coefficient of the leading Wronskian term is proportional to

    m(L−1)−(d−1)=(m−1)(L/2−1)≠0,

and its pole order is d+L−1>d, impossible. There are only two cases:
* L=1, necessarily m odd and d=(m+1)/2. Then u is regular and must be nonzero at s0, since u vanishing would reduce the pole order in (2) below d.
* L=2, d=m+1. Then u has pole order1, v pole order m.

Let R=v/u^m. Equation (2) implies

    R'=−K/(D u^(m+1)).                             (6)

At type L=1, R has pole order d−1. At type L=2, R is finite nonzero and the RHS of (6) is a unit, so R is unramified. At any finite point outside D=0, u and v are regular; if u vanishes it has a simple zero and v is nonzero by (2), so R has a pole of order m. Otherwise (6) has no zero or pole. Therefore:

**Every finite point at which R has a finite value is unramified.** The only possible finite-valued ramification point of the rational map R:P¹→P¹ is the source point infinity.

## 3. A rational integration reduces the middle equation to a binomial composition

Put z=q/u^δ (temporary rational coordinate, not the original input z). Substitute (5) and v=R u^m into (3) and cancel nonzero factors; grouping terms gives exactly

    (α k z^j−γ m l R) z' +2γ z R'=0.                (7)

Let B0=α(m+1)/(2γ) and S=R−B0 z^j. Since 2j−ml=−2/δ, the equation simplifies to 2γ z S'−γ m l z'S=0. Hence either S=0 or S^δ/z^m is a nonzero constant (rational function with derivative zero is constant in characteristic zero).

At s=0, D,H,A,g1 and b are nonzero (b from (5)), and u=H b, v=H a. Thus z(0)≠0 and

    R(0)/z(0)^j = α/γ ≠ B0   (m≥2).

So S is not zero. Since gcd(m,δ)=1, there exists a rational nonzero W with z=W^δ and S=C W^m for nonzero constant C: for δ=2 this follows from all valuations of z having even order in S²=C² z^m, and the algebraically closed constant field; δ=1 is immediate. Therefore exactly

    R=C W^m + B0 W^(m−1).                          (8)

R is nonconstant by (6); W is nonconstant. In particular W(0) is finite nonzero, with C W(0)+B0=α/γ.

## 4. Eliminate m>2, then eliminate all nonconstant D at m=2

The polynomial P(W)=C W^m+B0 W^(m−1) has derivative W^(m−2)(m C W+(m−1)B0). If m>2 it has two distinct finite critical points W=0 and W_*=−(m−1)B0/(mC), with distinct finite critical values 0 and (B0/m)W_*^(m−1)≠0. A nonconstant rational W is surjective over the algebraically closed field. Each of these critical values therefore gives a distinct source point at which R=P(W) is ramified with finite value. Section2 allows at most one such source point (infinity). Contradiction. Thus m=2.

For m=2 the L=1 type is impossible, so all roots of D are type L=2 (multiplicity3). The finite poles of R are exactly the zeros of u, simple, away from D, and each has order2. Let Z be their number. The quadratic P has its finite critical value attained only at a ramification point of R; this must be source infinity, hence R has finite value at infinity. Consequently Z≥1 and deg R=2Z. The finite poles have total ramification contribution Z; there is no other finite ramification, and infinity contributes at most deg R−1=2Z−1. Riemann–Hurwitz gives 4Z−2≤3Z−1, hence Z≤1. Thus Z=1, deg R=2 and deg W=1: W is a Möbius coordinate.

Suppose some s0 is a root of D. At that point u,v have orders −1,−2, and a,b orders −3,−2 respectively. H simple implies v/u and a/b have the same leading Laurent term, since v=H a+s² B and u=H b+s g1. In this case δ=1,j=1 and W=q/u has finite nonzero value at s0. Therefore

    R(s0)/W(s0)= lim [v/(u q)] = α/γ,

using v/u∼a/b=(α/γ)q. By (8) this reads C W(s0)+B0=α/γ, exactly the same equation as at s=0. Since W is Möbius and both values are finite, s0=0. But D(0)≠0. Contradiction. Thus D has no finite root, i.e. it is a nonzero constant. Scaling the input z by D reduces it to the already classified normalized ansatz of the prior theorem, m=2 only.

## 5. The D≡0 branch consists entirely of automorphisms

Here h=H(s) and the quotient coordinates are P0+r P1, Q0+r Q1 where

    P0=H s g1, P1=H G, Q0=H^m s^m B, Q1=H^m A.

The r coefficient of (1) gives P1' Q1−P1 Q1'=0. If G≡0 then the constant coefficient gives A P0'=−K, forcing A constant and P0 affine. Since P0(0)=0 and g1(0)H(0)≠0, H,g1 are constant nonzero. The original map is triangular up to the ordering (x,y,z), hence an automorphism.

If G≠0, Q1/P1=λ nonzero constant, and (1) gives A(λ P0−Q0)'=−Kλ. Again A constant nonzero and λP0−Q0 is a nonzero linear multiple of s. Dividing the equality by s shows H constant nonzero (H divides that scalar); then G constant nonzero by the ratio. It also forces g1−(G/A)s^(m−1)B constant nonzero. Now recover x directly from F3=xH, recover y from F2−(G/A)x^(m−1)F1, and z from F1. All are polynomial. Conversely any choices satisfying these elementary constant and triangular elimination conditions give a polynomial automorphism with constant Jacobian.

## Connections and limits

The [prior normalized degree proof](https://github.com/eliottcassidy2000/each-problem/commit/a9924cc017d76f59204f436e12909501141d42f0) is recovered after excluding D roots, but the rational integration (7)-(8) also gives the all-m exclusion directly. The [one-place contracted-component theorem](https://github.com/eliottcassidy2000/each-problem/commit/927bda94e616b144f7666425e9186700a0adc127) supplies the smooth boundary differential, and the [old fair Cauchy Wronskian](https://github.com/eliottcassidy2000/math/commit/31e5e42042f797bd20766e728fba0c0f916b5434) and [hidden affine zeta defect](https://github.com/eliottcassidy2000/math/commit/1debf830c7419e7751328173b7a20b3b8232a572) distinguish the actual punctures from the quotient. The [cross-order Kummer independence](https://github.com/eliottcassidy2000/math/commit/8b4a342db5b4ec5cde403b62614ad08a62505e47) relates to the power relation used to extract W; it is not required for the proof.

All arguments are algebraic identities, orders and Riemann–Hurwitz for a rational map in characteristic zero rather than an interpolation or bounded polynomial search. They do not rule out positive-characteristic D variants (derivative-zero powers, ramification and integer coefficients change), non-z-affine maps, or larger general Keller constructions.

## Finite reconstruction controls

Independently evaluated the literal three-by-three Jacobian (using integer polynomial derivatives and BigInt determinants) on the cube x,y,z∈{−2,−1,0,1,2}, for each of the following 11 maps. All 1,375 checks matched the stated constant K:
* D=0, each m=2,...,9, take A=2, B=2(1+s²), g1=7+5s^(m−1)(1+s²), G=5, H=3. Then K=−42. These verify the explicit triangular elimination branch at various weights.
* m=2, D=d constant for d∈{1,2,−3}, A=d(1+s)^3, B=4+7s+3s², g1=1+12s+9s², G=3d(1+s)^2, H=2−3s. These are the normalized original example after replacing z with d z; K=−2d.
The direct determinant checks concern the surviving families, not a finite test for the excluded nonconstant-polynomial branch. The exclusion is the rational critical-value proof above.
