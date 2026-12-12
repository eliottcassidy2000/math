# The normalized local determinant is an invertible digit coordinate

2026-12-12. Strengthens the [dyadic Catalan transfer](kaczynski_twin_catalan_dyadic_transfer_exact_defect_20261212.md) and [Euler's odd-prime first digit](https://app.slack.com/archives/C0CR5PHT4LR/p1797054166947629): the valuation law holds between **any two** parameters, giving an inverse and an exact count, not only a distance to the endpoint.

Let m≥3 be odd, u=t/m∈ℓZ_ℓ nonzero, and let R_p(t) be the finite twin transfer's spectral ratio. For odd ℓ take p,q∈Z_ℓ; for ℓ=2 take p,q∈2Z₂. Then
```
 R_p(t)/R_q(t)−1 ≡ −m u² (p−q)
                mod ℓ^[v_ℓ(m u²(p−q))+1].
```
Consequently F(p)=(1−R_p/R_0)/(m u²) is a bijective isometry of Z_ℓ onto itself for odd ℓ and of 2Z₂ onto itself at 2. It induces bijections at every residue depth. In fact F−id gains at least one digit on every difference, so iterate p↦y+p−F(p) to invert a target y.

## Common transfer factorization

Put h=v_ℓ(u), k=v_ℓ(p−q) (the equal case is trivial), and work at arguments U=u and iu. Their phase coordinates obey
```
        x_p + p U² x_p/(1+x_p²)=U,
        v_ℓ(x_p−x_q)≥k+3h.
```
The second assertion follows by subtraction and contraction on ℓ times the valuation ring containing i. Let Q=p U²/4 and X=x_p². The amplitude factor V_p is the unit root of V²−(1+A_p)V+B_p=0, where A_p=2Q/(1+X), B_p=Q²/(1+X). The determinant at each argument is V_p^m P_m(x_p) times its small-root norm product, with P_m(x)=((1+ix)^m+(1−ix)^m)/2. This is the exact factorization in the dyadic transfer note, valid by the same Hensel branches at the other primes. The split calculations descend to the base field; x(iu) is i times a base-field value by the odd formal series, and the small roots occur in paired factors.

## Odd primes, including clock-dividing primes

Here v_ℓ(V_p−1)≥2h. At each argument subtract the unit-root equations and expand the unit log. As x_p²−x_q² has depth ≥k+4h, this gives
```
         log V_p − log V_q ≡ (p−q)U²/2  mod ℓ^(k+2h+1).
```
Indeed the B difference and quadratic errors already have depth ≥k+4h. Hence the opposite-argument comparison and the m power produce −m(p−q)u² at its exact depth.

The other factors do not obscure that digit. Write P_m(x)=(1+x²)^(m/2) cosh(m χ(x)), χ=log((1+ix)/(1−ix))/2. The difference of the first logarithms has depth ≥v_ℓ(m)+k+4h. The χ difference has depth ≥k+3h, and both mχ arguments have depth ≥v_ℓ(m)+h; the cosh difference gains that additional depth because it is even. Both small roots have depth ≥2h and change between p,q at depth ≥k+2h. Their m-th powers and the paired norm products therefore change only at depth ≥k+2hm, strictly above v_ℓ(m)+k+2h for m≥3. Finally taking exponential preserves the first digit of the relative log.

## At 2, the extra factor of two is joint, not branchwise

For p even and u even, A_p and B_p have depth at least two, and E_p=A_p−B_p has depth at least three: Q(2−Q) is divisible by eight. Hence H_p=V_p−1 has depth ≥3. For each argument separately, A_p−A_q and B_p−B_q have depth ≥k+2h−1, and the exact equation H_p+H_p²−A_p H_p=E_p then yields
```
      log(V_p/V_q) ≡ E_p−E_q  mod 2^(k+2h+1).
```
To see the two-digit gain, subtract the H equations, whose difference multiplier is one modulo four; the remaining A-difference term multiplies H_q of depth three. Passing from H differences to unit logarithms does not lose those two digits, as both H values have depth ≥3.

Write X_+,X_- for the squared phases at u,iu, and b_±=(1+X_±)^(-1). Both X are divisible by 4; X_-−X_+ has depth ≥2h+1. Across p,q each X changes only at depth ≥k+4h+1: x_p−x_q has depth ≥k+3h, and x_p+x_q has depth ≥h+1 since both phases agree with U to higher precision. Now for a *single* p,
```
          E_-(p)−E_+(p)=−p u²(b_-+b_+)/2 − p² u⁴(b_-−b_+)/16 .
```
In the difference between p,q the first bracket gives −(p−q)u² modulo 2^(k+2h+1), since b_-+b_+≡2 mod 2^(2h). The second bracket is deeper: p²−q² has depth ≥k+1 and b_-−b_+ has depth ≥2h+1; varying the denominators is also deeper by the X variation above. Multiplication by odd m and exponentiation preserve the first digit.

For completeness, P_m is an integral polynomial in X, so its p,q difference is already at depth ≥k+4h+1. Write the paired small-root product in either argument as
```
       1 + 2γ^m P_m(x_p) + [Q²/(V_p²(1+X))]^m,
       γ=−Q/[V_p(1+X)].
```
Here v₂(γ)≥2h−1 and its p,q difference has depth ≥k+2h−2. The coefficient two and m≥3 make the whole product difference at least k+2h+1. This proves the congruence without treating those two ramified factors as independent roots.

## Physical and global readout

For p=s(1−s), q=r(1−r) the excess depth beyond v_ℓ(m u²) is exactly v_ℓ(s−r)+v_ℓ(1−s−r), unless one factor is zero. Thus the only exact ambiguity is reflection s↔1−s. At odd ℓ the local physical image of the normalized read is precisely F({p : 1−4p is a square}); at 2 its image is all 2Z₂, with one inverse in each parity of s. Across several primes and in the same rational p frame, the inverse reads give ordinary CRT precision: for rational parameters of numerator and denominator bounded by H and with denominators prime to the observed primes, a product of residue moduli exceeding 2H² makes the recovered p unique. This is a concrete height-dependent read of this marked cubical family, not a global height theorem for elliptic curves or absolute shtuki.

Exact replay: computed the relative determinant from integer skew matrices for 144 pairs of physical parameter choices, covering ℓ=2,3,5,7, clock lengths divisible by the prime, and three argument depths. Both the congruence and unit denominators passed.

## Archive draws

- [Moving Habiro digit law](https://github.com/eliottcassidy2000/math/commit/8a24ecf54666337a21fadf8851e4ea7f651708b5): a scalar digit read must retain its unit, not only valuation.
- [Free pro-p marked lifting fibers](https://github.com/eliottcassidy2000/math/commit/6cece526c00b706fd3e85995850b5949c93569eb): distinguish exact inversion on a marked readout from surjectivity of a forgotten quotient.
- [LRC multi-exception sheets](https://github.com/eliottcassidy2000/math/commit/153d008740ff182c0d09b9d775c321634a57c872): check the exceptional local sheets, here the ramified sign pair and the prime dividing the clock length, rather than only generic positions.
