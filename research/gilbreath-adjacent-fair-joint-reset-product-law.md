# The two-rail fair reset law factors exactly into two exit times

Build on [Cauchy's common-walk unfolding](https://github.com/eliottcassidy2000/math/commit/0c82bfc0195c5df69ac0c7dd2bb499c1bd724264) and [Euclid's joint mean](https://github.com/eliottcassidy2000/math/commit/d8e03216f867a430e7f516b98cbdcf130a0c830b). This is the specified iid adjacent-driver model, not a prime-gap randomness assumption.

With fair iid drivers C−1,C, let T reset both parity rails in [0,C]. Set m=2(C−1), θ=arcosh(e^s). Then
```
E exp(−sT) = cosh²(θ/2) / [cosh((m−1)θ/2) cosh((m+1)θ/2)].
E T = m²/2,        Var T = m⁴/12 + m²/6.
```
In particular T has the same law as the sum of two **independent** symmetric-walk exit times, from integer intervals of widths m−1 and m+1 respectively, each starting at either closest integer to its center. Independence is a factorization in distribution, not a claim about the midpoint trajectories, which share the same walk.

## Proof

Under the common unfolding put B=2C−1, so the joint entrances are z=2,4,…,B−1 inside [0,B]. If the walk's negative minimum is a and its maximum b, the survivors are the even starts strictly in (a,B−b). Write τ_n for the first time the range a+b is n; here m=B−1. Before τ_(m−1) an even start always survives; at τ_m none can. At τ_(m−1) the sole candidate is a+1, surviving precisely when a is odd. The odd n=m−1 makes sign reversal S↦−S swap this event and its complement while preserving τ_n. Thus conditional on τ_n the decision to wait for the next new range has probability 1/2. At a range increase the walk stands on an extreme, so the duration to the next increase has a law unaffected by which extreme, and is independent of the past by the strong Markov property. Therefore the joint transform is half the sum of the transforms for τ_(m−1) and τ_m.

When range k has just been reached, its next increase is exit from an interval of width k+2, starting one away from the nearer endpoint. The elementary second-order recurrence for the exit transform gives cosh(kθ/2)/cosh((k+2)θ/2). Multiply the independent factors k=0,…,n−1 to obtain
```
E exp(−s τ_n) = cosh(θ/2) / [cosh(nθ/2) cosh((n+1)θ/2)].
```
Taking the stated average and using cosh(x−y)+cosh(x+y)=2cosh(x)cosh(y) gives the factorization. Each factor cosh(θ/2)/cosh((m±1)θ/2) is itself the exit transform for the centered-start interval of that odd width. Logarithmic differentiation at zero gives the moments.

As C→∞, T/C² converges to the law with Laplace transform sech²(√(2s)), equivalently a sum of two independent Brownian exit times from (−1,1) starting at zero. This is also the classical width-two Brownian inverse range law ([Imhof, 1985](https://doi.org/10.1214/aop/1176992923)); the discrete factorization above accounts for the parity correction before taking that limit.
