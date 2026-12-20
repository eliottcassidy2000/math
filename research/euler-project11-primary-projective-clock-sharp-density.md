# An infinitesimal criterion for the sharp projective cancellation clock

In [the projective cancellation theorem](https://github.com/eliottcassidy2000/math/blob/0f173b8fe8029bd46290e6604407fa0e0be47e87/research/project11-primary-cancellation-projective-return-clock.md), let L_s be the order of the companion C modulo scalar units at precision p^s. For s≥2 write C^(L_s)=u(I+p^s B), u a scalar unit. A sharp formula inside that return class depends only on one infinitesimal projective direction and a marked coordinate flag.

Let Q=s+e(r−2). Suppose the (r−1)-th coordinate of B e_r is a unit. Then maximal loss occurs **exactly** when n+1 is divisible by L_s p^(Q−s). Its density is 1/(L_s p^(Q−s)), attaining the lower density permitted by the general clock theorem. Under this condition L_Q=L_s p^(Q−s). The assertion is conditional on the marked coordinate, not just on nonscalarity of B.

Indeed every maximal loss first requires n+1=L_s m. For every positive integer m, with t=v_p(m), the binomial expansion gives
```
 (I+p^s B)^m = I + m p^s B  mod p^(s+t+1).
```
To bound the other terms, use v_p(binomial(m,j))≥t−v_p(j), from j binom(m,j)=m binom(m−1,j−1). For j≥2, (j−1)s−v_p(j)≥1 because s≥2. Thus that marked coordinate has valuation exactly s+t, and the test at its required precision Q forces t≥Q−s. Conversely that inequality makes every off-diagonal entry in the column vanish modulo p^Q, so all coordinate tests pass. It also makes the whole matrix scalar modulo p^Q, and for smaller t the marked coordinate witnesses failure, proving the period identity.

The unit condition has an explicit example in every rank and prime. In the marked companion basis take C to have characteristic polynomial X^r−1−p^s X^(r−1); the last coefficient is a unit. Mod p^s, C is the cyclic shift of the r coordinate vectors, so its projective order is exactly r. Its characteristic equation gives C^r=I+p^s C^(r−1). Mod p, the companion sends e_r to e_1 and shifts e_1 along the consecutive basis vectors, hence C^(r−1)e_r=e_(r−1) mod p. This is precisely the marked unit condition. Consequently the full density loss factor p^(e(r−2)) really occurs at any chosen phase s≥2 for a suitable ordinary link. No claim is made that one fixed companion realizes it at every s or that this is a geometric Frobenius calculation.
