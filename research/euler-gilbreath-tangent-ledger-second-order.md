# Second-order corner ledgers at exact tangent totals

Use the [phase-resolved ledger](https://github.com/eliottcassidy2000/math/blob/fb09712c39ee079f38681b55d9080526adf9cc69/research/gilbreath-corner-ledgers-phase-resolved-tail.md) and the [centered corner coefficients](https://github.com/eliottcassidy2000/math/blob/64bde12eb6ae86d62fafd908203422f3516287a4/research/gilbreath-deficit-corner-sawtooth-law.md). At exact tangent total D=sk, with integer k growing and capacity not binding, the first phase vanishes. The next corrections are explicit. For the unweighted ledgers,

    P(sk) = A log(sk) + C₊ + (A/24−A₁/2)/k² + O(k⁻⁴),
    N(sk) = A log(sk) + C₋ + (A/24−A₁/2)/k² + O(k⁻⁴).

For p>0 the weighted atomic tail has the expansion

    P_p(sk) = s⁻ᵖ [ (A/p)k⁻ᵖ + ((A₁−p C A)/(p+2)−A(p+1)/24) k⁻ᵖ⁻² ]
              + O_p(k⁻ᵖ⁻⁴).

Here A,A₁ are the leading and cubic centered coefficients of the derivative jump and C is the switch-location bias.

For proof, write n=m−1/2. The weighted jump is s⁻ᵖ[A n⁻ᵖ⁻¹+(A₁−p C A)n⁻ᵖ⁻³+O_p(n⁻ᵖ⁻⁵)] by multiplying the two stated corner expansions. The first omitted midpoint is k+1/2. For a>1,

    Σ_(m=k+1)^∞ (m−1/2)^(-a)
      = k^(1−a)/(a−1) − (a/24)k^(−a−1) + O_a(k^(−a−3)).

This follows by integrating the Taylor expansion on each unit cell about its midpoint: integral minus midpoint sum is one twenty-fourth of the second-derivative sum plus an error controlled by the integrated fourth derivative. Replacing the second-derivative sum by its integral incurs another fourth-derivative error. The same midpoint correction at a=1 holds for the convergent sum of differences against cell integrals. Applying it at a=1 to the leading jump term and summing the cubic residual gives the unweighted atomic coefficient. At D=sk the optimizing lanes have exact deficit s, so G'(sk)=Δ'(s)=M. The two unweighted renormalized ledgers are therefore exactly equal at these totals by the signed balance identity, including the second correction.

These are Gaussian coefficient asymptotics, not prime estimates.
