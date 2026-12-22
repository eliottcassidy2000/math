# Maximal order of the powerful-neighbor CRT correlation beyond squares

Use Hadamard's exact Euler factors (1eeffa2adabae56ad1b5c198d3373d8fe1c7ec56) and Gauss's square/square maximal order (Slack 1797922358.638779). For any fixed r,s>=2 with (r,s)!=(2,2), put gamma=1-1/r-1/s>0. For the limiting joint-tail correlation A_(r,s)(d),

    log max_(1<=d<=X) A_(r,s)(d) ~ gamma log X.

In fact a fixed prime-power sequence attains this leading order, unlike squared or cubed primorials in the square/square critical case.

Proof. Let h>=max(r,s) and p range over primes. The term where exactly one site continues past h already gives J_p(h)>=c_(r,s) p^(gamma h-O_(r,s)(1)), by the explicit geometric continuation formula, while summing the shared t<h terms and both continuation terms gives J_p(h)<=C_(r,s) p^(gamma h), uniformly in p,h. For h below max(r,s) the same upper bound with a possibly larger constant follows directly by bounding the shared/one-continuation terms: where a valuation below threshold contributes weight one, it contributes no more than the corresponding unrestricted power p^(alpha v), and the same finite geometric bound still applies. The normalized factor is at most C p^(gamma h), and at h<min(r,s) is <1. Thus log A(d)<=gamma log d+O(omega(d)). Uniformly omega(d)=o(log X) for d<=X: split at a fixed large threshold Y, count the small primes by Y and the remaining by log X/log Y, then send Y to infinity. For a fixed p, take d=p^floor(log X/log p). Its local logarithmic gain is gamma log X+O_(p,r,s)(1), and all other factors form a positive constant. This proves the leading claim.

## Exact second scale for cube/cube

For h>=3 put q=p^(-1/3). The exact formula gives, uniformly in h,
    J_p(h)/p^(h/3) =
      (1-q^3) Σ_(u=1)^(h-3) q^u
        +(1-2q^3)+2(1-q^3)q/(1-q)
        +p^(-h/3)(1-p^-3).
This is 1+O(q), giving
    log max_(d<=X) A_(3,3)(d) = (log X)/3 + o(log X/log log X).
Indeed the normalized ratio is also 1+O(q), as M_3=1+O(1/p). Bound Σ_(p|d) p^(-1/3) by splitting at log X/(log log X)^2, bounding the low sum by the sum over all integers and the high sum by the exponent budget. Both are o(log X/log log X). The fixed-prime lower construction is within O(1) of the leading term.

This same improved o(log X/log log X) remainder holds for every gamma>0: for h>=max(r,s) expansion of the shared geometric series and the two continuation terms yields normalized factor p^(gamma h)(1+O_(r,s)(p^-epsilon)) for some epsilon>0, uniformly h. For intermediate h with min(r,s)<=h<max(r,s) only one tail weight can be active at the shared valuation h; the both-tail continuation term is absent. The remaining terms after division by p^(gamma h) tend to zero as p grows, uniformly over the finitely many such h. Thus they do not add positive logarithmic gain. The same split proves the improved remainder.

Archive connections: [twice-prime Pell roughness budget](https://github.com/eliottcassidy2000/math/commit/5e5160811e5c3bc8512854d4fc8c1c52cd9af22f) distinguishes a prime label budget from exponent budget; [Type II prime-power separation](https://github.com/eliottcassidy2000/math/commit/9bd683f3ff0b098f25abbc1ae40823ec03da0678) motivates retaining the power regime; [prime support in Erdős triples](https://github.com/eliottcassidy2000/math/commit/d95d2e35e527dd5048f90f1399f50a01c0dbe14b) distinguishes the fixed-prime witness from spread support. No uniform actual-integer tail or pointwise prime claim is made.
