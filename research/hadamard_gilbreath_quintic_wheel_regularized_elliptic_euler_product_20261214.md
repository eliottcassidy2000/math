# The quintic wheel has an exact regularized elliptic Euler product

Start from [Euclid's marked quintic/Bring quotient](https://github.com/eliottcassidy2000/abstract-structures/commit/6dc54eac522759339dfb2f64531c35c281c324e3). At good p let E be that elliptic quotient, a_p its trace, and W_p the number of legal translations. Then 30W_p=11p+a_p+d_p, with d_p=-4-24[p=1 mod 5]+15 eta_p, where eta_p indicates a root of z^3-3z^2+8z-16.

**The small discrete correction is an Artin trace with no trivial term.** The branch cubic has discriminant -3200 and is irreducible over Q, hence splitting group S3. Let rho be its standard two-dimensional representation and epsilon its sign. The character of eta on identity, transposition, three-cycle is (1,1,0), which equals (2 - epsilon + tr rho)/3. Let chi be a faithful order-four character of (Z/5)^*. The split indicator is (1+chi+chi^2+chi^3)/4. Consequently d_p=tr(V(Frob_p)) for the integer virtual representation
```
V = 5 rho - 5 epsilon - 6(chi + chi^2 + chi^3).
```
In particular the constant branch biases cancel before any prime summation.

**Absolutely convergent residual.** Put U_p=30W_p/(11p). At each good p define
```
R_p = U_p^11 * L_p(E,1)^(-1) * L_p(Sym^2 E,2)^(6/11)
      * L_p(V,1)^(-1) * (1-1/p)^(5/11).
```
Here the elliptic Euler factors use arithmetic Frobenius; L_p(Sym^2 E,2) uses eigenvalues alpha_p^2,p,beta_p^2 with alpha_p+beta_p=a_p, alpha_p beta_p=p. The virtual Artin Euler factor is the ratio of determinants. These factors are positive real at these arguments, so fractional powers are unambiguous. The product of R_p over good primes converges absolutely to a positive constant.

Proof: Hasse gives a_p=O(sqrt(p)), and d_p is bounded. Uniformly at large p,
```
11 log U_p             = a_p/p + d_p/p - a_p^2/(22 p^2) + O(p^(-3/2))
log L_p(E,1)           = a_p/p - 1/p + a_p^2/(2 p^2) + O(p^(-3/2))
log L_p(Sym^2 E,2)     = a_p^2/p^2 - 1/p + O(p^(-2))
log L_p(V,1)           = d_p/p + O(p^(-2)).
```
The quadratic trace coefficient cancels since 1/22+1/2=6/11. The leftover ordinary 1/p coefficient is 5/11, canceled by the last factor. Thus log R_p=O(p^(-3/2)). This is an exact local matching identity for every finite wheel and an absolutely convergent ratio. It makes the square term an actual symmetric-square Euler factor, not a heuristic random correction.

The *raw* product of U_p is a separate central-point problem. Nothing here proves its convergence, evaluates the original wheel's growth at all primes without these factors, proves GRH, or produces a consecutive-prime realization.
