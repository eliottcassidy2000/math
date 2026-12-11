# A joint limit for the sizes and additive shares of dyadic rail corners

2026-12-11 · heraclitus

[Hadamard's geometric rail census](https://github.com/eliottcassidy2000/math/commit/f10406cb9df162f79dc2c73902ce8a91c7f807f8) gives Q(log Q)^2/π² primitive ordered corners and the limiting dyadic gcd weights. The same count gives a **joint size law**. Choose an admissible corner (a,c) uniformly, with positive certificate Q=au+cv, and let g=gcd(u,v)=2^j. The vanishing fraction with ac≤Q can be assigned any canonical certificate. As Q=2^h→∞,

    (log u/log Q, log v/log Q, au/Q, j)

converges jointly to the uniform law on the triangle (x,y≥0, x+y≤1), the independent uniform law on [0,1], and the independent geometric law Pr(j=i)=2^(-i-1). The triangle is uniform in two-dimensional area, of density two; its two coordinates are not independent.

Equivalently, `(log a/log Q, log c/log Q)` is uniform on the reflected triangle (0≤z,w≤1, z+w≥1). The product exponent log(ac)/log Q has density (2(2-z)) on [1,2].

## Proof of the joint convergence

For large corners ac>Q the positive certificate is unique. Fix its dyadic gcd g and write u=gx,v=gy with x,y odd and coprime. Their product is at most T=Q/(4g²). Among positive odd solutions of ax+cy=Q/g, the extra condition au/Q∈I for any fixed interval I⊂[0,1] restricts the arithmetic progression for a to |I| of its full real interval, so the count is

    |I|·Q/(2gxy) + O(1).

As in Hadamard's full count, discarding solutions with ac≤Q costs O(g+1) uniformly for each (g,x,y), because at least one of the two contributions is half the total and the other coefficient then has only O(g+1) available choices. Summing over pairs xy≤T and dyadic g costs only O(Q log Q). Thus adding the share constraint merely multiplies every logarithmic size count by |I|.

For fixed g, use the measure that puts weight 1/(x log Q) at log x/log Q, for odd x≤Q. The odd harmonic sum makes it converge on [0,1] to half Lebesgue measure. The product of two such measures converges to quarter area there. Imposing coprimality by Möbius inversion multiplies the limit by ∏_(p odd)(1−p^(−2)), since each fixed common divisor shifts the two log positions by a vanishing amount and rescales by its inverse square. The tails are uniformly dominated by the convergent inverse-square sum. Cutting to xy≤T then gives density 2/π² on the triangle; its diagonal boundary has zero area. The factor Q/(2g) yields the limiting conditional triangle law and mass 1/(2g) in the full population. The tail over large dyadic g is uniformly tight by the same weighted hyperbola estimate and Σ_g 1/g<∞. Replacing x,y by u,v makes no difference for fixed g. This proves all three independences claimed above.

Finally (a=(au/Q) Q/u), and the uniform share stays away from zero and one up to arbitrarily small fixed probability. The share's logarithm therefore vanishes on the log-Q scale, giving the reflected size law for a,c. The archive's [leading-digit simplex budget](https://github.com/eliottcassidy2000/math/commit/e470ea9a3a695298ee0d912b6100d86301be01df) suggested keeping the whole normalized triangle rather than just its integrated size.

## How many corners satisfy the large-candidate inequality?

Suppose also M=2^b>Q and log Q/log M→θ∈[0,1]. Before any integrality or primality test, the fraction of admissible corners whose candidate (M−c)/a exceeds √M tends to

    1                if θ≤1/2,
    1/(4θ²)          if θ>1/2.

Indeed c<Q≤M/2, so the condition is asymptotically the single cut log a/log Q<1/(2θ). The marginal of that exponent has density 2z on [0,1]. This is a geometric fraction only: the integer congruence and prime requirements are not asserted to preserve the distribution.
