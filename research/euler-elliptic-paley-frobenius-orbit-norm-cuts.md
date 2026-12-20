# Nonsplit branch divisors: norm the orbit, not its sign

The [split projective Paley read](https://github.com/eliottcassidy2000/math/blob/fbca6d9a87d93baca21c28052d5051a66667a195/research/elliptic-projective-paley-anchored-twist-gram.md) extends to **every separable binary quartic over an odd finite field**, with a marked unramified fiber and its sign. This is a local counting identity.

Choose nonzero base-field vectors v_x and v_t; t is not a branch point. For each Frobenius orbit O of size d choose one branch point b and one vector v_b over F_(q^d). Read

    R_O(t,x) = chi_(q^d)( det(v_b,v_x) / det(v_b,v_t) ).

At a rational branch point set the aggregate read to zero. Otherwise multiply these reads **once per orbit**, not once per member of the orbit. Indeed chi_(q^d)(z) = chi_q(Norm(z)), by the finite-field exponent formula. The norm multiplies the conjugate determinant ratios, exactly the contribution of that orbit to F(v_x)/F(v_t). The normalization of v_b cancels before the norm. Replacing either base vector by a scalar multiplies the aggregate argument by a fourth power, since the sum of orbit sizes is four. Coordinate changes cancel in each individual ratio. Thus the aggregate is chi_q(F(v_x)/F(v_t)); multiply by the supplied fiber sign chi_q(F(v_t)) and sum its negative to get the Frobenius trace. Each factor is the product of two named arrow signs on the orbit's minimal extension board (a tournament when q^d = 3 mod 4, otherwise a symmetric signed board). For a short Weierstrass model use the binary quartic V(U^3+aUV^2+bV^3); the branch at infinity is included.

**Why use minimal extensions or actual norms?** Moving one orbit of size d to an extension of relative even degree trivializes its nonzero quadratic sign. In particular, all base-field nonzero fiber values become squares if one simply reads the whole quartic on F_(q²). Keeping a sign only after the common extension can lose the entire twist.

**Check.** Over F_7 the cubic x³+3 has no root, and the branch orbit sizes are 1 and 3. At t=1 its value is 4. The seven affine signs are -1,+1,+1,+1,+1,+1,+1, with the infinity read zero. The resulting trace is -5. Multiplying the equation's right side by 3 makes the reference nonsplit and changes the trace to +5, without altering the branch orbits. This introduces no global rank or BSD step.
