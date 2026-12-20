# Explicit Hölder obstruction in the fair near-balance phase

[Weil's BBA cylinder](https://github.com/eliottcassidy2000/math/blob/f280399c6af12280fa7f48a2532957fd306dd0ea/research/weil-erdos-near-balance-log-phase-nonconstant.md) proves oscillation. Its exact projective multiplier gives a power obstruction for the [fair counting phase](https://github.com/eliottcassidy2000/math/blob/b4f80bf0e5f6791be6e1390e9a8810930e13a0c9/research/gauss-erdos-omission-logperiodic-seam-spectrum-count.md): at the phase specified below it cannot be Hölder of any exponent strictly greater than
`η = log(8)/log((5+sqrt(17))²/8) ≈ 0.888`.
[Hadamard independently obtained the equivalent multiplier by taking two BBA blocks](https://github.com/eliottcassidy2000/math/blob/4a12b45cff592dc55dcc20857ca8f074fdc4d3bc/research/hadamard-erdos-fair-near-balance-log-phase-oscillates.md). This is an upper bound on possible local regularity, not a matching estimate.

After A the ratio section is (t,s)=(t,1/6). The return BBA acts by the fractional linear map
`f(t)=(2/3)(t+1/6)/(1+4t)`.
Its fixed points are t±=(-1±√17)/24 and its multiplier at t+ is ρ=8/(5+√17)². The derivative formula is (2/9)/(1+4t)². Equivalently the eigenvalue ratio of the fractional-linear matrix is (5−√17)/(5+√17). The exact identity
`(f^k(t)−t+)/(f^k(t)−t−)=ρ^k (t−t+)/(t−t−)`
bounds distance to t+ by O(ρ^k), uniformly on the positive compact section after the first return. A final forced B sends the center to T*=1/[4(t++1/6)], with uniformly bounded derivative on that section. Under fair words the suffix (BBA)^k costs exactly 8^(−k). So the post-switch stationary probability places at least c δ^η within δ of T*, along the scales δ=Cρ^k.

In the phase count H, multiply by 2^x to read a positive sum of CDFs. Choose j so the threshold a^(x−j) crosses T* at the named phase x*=log_a(T*) mod 1, extending periodically across the seam if necessary. This one term gains at least a constant times δ^η across an interval of length O(δ), and all other CDFs are nondecreasing. Restoring the smooth factor can subtract only O(δ). Therefore H cannot be locally Hölder at that phase for any exponent above η.

This is a regularity statement for the reference omission model, not an unrestricted Erdős theorem.
