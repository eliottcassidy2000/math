# The Fermat-line quotient roots strictly interlace six exponents apart

**Partial result.** The [generalized Fermat task](https://github.com/KStarGamer/prompts-for-problems-i-like/blob/main/generalised-flt.md) explicitly asks about the collinear points and the factors left over after removing trivial and cyclotomic factors. For odd n≥9, the n-th and (n+6)-th real quotient polynomials strictly interlace. In particular they give a positive rank-one matrix compression. This is an order statement about the roots, not irreducibility, an improvement of the minimum algebraic degree, or a solution of generalized Fermat.

Use the Cauchy–Liouville–Mirimanoff notation of [Tzermias, §2 and Lemma 2.2](https://doi.org/10.4153/CMB-2007-030-7). With t=−X the Fermat-line equation is t^n+(1−t)^n=1. The quotient variable is J=(t²−t+1)^3/[t²(1−t)^2]. Write T_n for the monic quotient polynomial. Its degree is m=(n−3−2b)/6, where b is 0, 1, or 2 for n≡0,2, or 1 mod 3 respectively. The published real-rootedness and negativity imply that its m simple real roots are precisely the images of the t-solutions in the following chart: J runs bijectively over the negative reals as t=1/2+i y, y>sqrt(3)/2. Indeed, in the variable Y=y² the map is −(Y−3/4)^3/(Y+1/4)^2, strictly decreasing; trivial or primitive-sixth-root points cannot occur there.

## Phase comparison

Put t=e^{iθ}/(2 cos θ), π/3<θ<π/2, and s=2 cos θ∈(0,1). Set F_n(θ)=cos(nθ)−s^n/2 and a_n=arcsin(s^n/2). At a zero of F_n the phase nθ mod 2π is ±φ_n with φ_n=π/2−a_n. The step n→n+6 adds δ=6θ−2π∈(0,π) modulo 2π. The key bounds are

    a_n−a_(n+6) < δ < π−a_n−a_(n+6).

Write x=π/2−θ, so s=2 sin x, 0<x<π/6 and δ=π−6x. For the upper bound, a_n and a_(n+6) are each at most x, hence their sum is less than 6x. For the lower bound, the function z↦arcsin(z)−arcsin(s^6 z) increases for z∈[0,1/2], so a_n−a_(n+6) ≤ x−arcsin(64 sin^7 x). If 7x−π≤0 the desired strict inequality is immediate. Otherwise 0<7x−π<π/6, and writing u=sin x gives

    64u^7 − sin(7x−π) = 7u(1−4u²)^2 > 0.

The sine comparison gives arcsin(64 sin^7 x)>7x−π, proving the lower bound.

If nθ is +φ_n modulo 2π, adding δ lands strictly between φ_(n+6) and 2π−φ_(n+6), so F_(n+6)<0. If nθ is −φ_n, adding δ lands between −φ_(n+6) and +φ_(n+6), so F_(n+6)>0. Thus at each old zero F_(n+6) has the sign of −sin(nθ). This is also the sign of F'_n: the other term in F'_n/n is (s^n/2)tan θ<sin θ, while |sin(nθ)|>sin θ at an interior zero, since s^n/2<cos θ for n>1.

## Counting all interlacing slots

At the left endpoint just inside the interval, the sign of F_n depends only on n modulo 6. It is negative for residue 3 (negative value), positive for residue 5 (zero with positive derivative), and negative for residue 1 (zero with zero first derivative and second derivative 2n(1−n)<0). Thus F_n and F_(n+6) have the same left-hand sign. At the right endpoint approached from the left, the sign of F_n is sin(nπ/2), since the cosine vanishes linearly and the subtracted term to order n; this sign reverses at n+6. The derivative sign comparisons now give a new root before the first old root, between each consecutive pair, and after the last old root. These m+1 slots use up the entire degree of T_(n+6). Reversing order by J preserves strict interlacing. As a sanity check, numerical bisection reproduced the counts for all 99 odd exponents 9 through 205 (1,683 roots, 96 adjacent comparisons); the proof does not rely on numerical values.

## A matrix dictionary and its limitation

Order the roots λ_i of T_(n+6) increasingly. Interlacing gives w_i=T_n(λ_i)/T'_(n+6)(λ_i)>0 by matching the signs of the numerator and denominator. Partial fractions give T_n(z)/T_(n+6)(z)=Σ_i w_i/(z−λ_i) and monicity gives Σ_i w_i=1. Thus T_n is the characteristic polynomial of the compression of diag(λ_i) to the orthogonal complement of the unit vector with entries sqrt(w_i): in an orthonormal basis ending in that vector, the last diagonal entry of the resolvent is the principal cofactor ratio. This is an exact adjacent spectral model, not a common integral matrix pencil, a theorem about the Galois groups, or a route that by itself forces irreducibility. In particular all the weights are positive, but no compatible rational or integral choice of a vector across the whole family follows.
