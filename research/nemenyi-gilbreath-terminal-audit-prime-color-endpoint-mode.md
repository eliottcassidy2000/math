# Terminal Gilbreath parity has one exceptional endpoint mode

Take n=2^m consecutive half-gaps between n+1 odd primes and audit the last k parity entries of the right fringe. Let B be the least power of two ≥k (1≤k≤n) and L=n/B. The parity of each half-gap is the XOR of the mod-4 colors of its adjacent primes. In these color coordinates:

- The apex parity is exactly the XOR of the two endpoint colors, a two-site read regardless of n.
- Every nonzero linear combination of the terminal k parity reads **other than the apex alone** touches at least 2L named prime colors. For k≥2 the bound is attained.

This is a deterministic account of which characters must be controlled; no independence of prime residues is assumed.

## Pascal factor with the extra boundary bit

Index colors y_i from the right, so the half-gap's parity is y_i XOR y_(i+1). In the polynomial register over F₂, a fringe read at depth j has mask (1+z)^(j+1) on the colors (the extra factor comes from adjacent subtraction). Thus the terminal bank spans the successive powers (1+z)^(n−k+1),…,(1+z)^n. The last power is 1+z^n, reading just endpoints.

Factor any mask in this span as S(z)q(z) with

    S(z)=(1+z)^(n−B) = 1+z^B+…+z^((L−1)B),
    degree(q)≤B,  and  (1+z)^(B−k+1) divides q(z).

If q has t nonzero coefficients at positions 1,…,B−1, all these positions replicate L times without overlaps. Positions congruent to zero mod B instead give endpoint bits q_0,q_B and L−1 interior copies of q_0 XOR q_B. Because q(1)=0, the latter bit equals t mod 2. Hence the exact named support size is

    L t + (L−1)(t mod 2) + q_0 + q_B,

where the final addition is in the integers. If t=0 the only nonzero mask is the apex. If t=1 the expression is 2L, and if t≥2 it is at least 2L. For k≥2, B/2+1≤k, so the bank contains (1+z)^(n−B/2). Its quotient q=(1+z)^(B/2)=1+z^(B/2) attains 2L. When L=1, other masks may also touch just two colors, so “exceptional” refers to the isolated endpoint formula rather than uniqueness of minimum weight at that scale.

## Independent-color control, not a prime model

Suppose instead that the n+1 input colors are independent signs with means bounded by ρ in absolute value. Compare the terminal vector's law to the law keeping its *actual apex marginal* and replacing the other k−1 readouts by independent fair bits independent of that apex. Fourier inversion and Cauchy–Schwarz give total variation at most

    1/2 sqrt(2^k−2) ρ^(2L).

Indeed the two laws agree on the zero and apex characters. Each other coefficient of the comparison law is zero, while the coefficient of the observed law factors over at least 2L colors. For an arbitrary dependent law, replace the last expression by one half the square root of the sum of squared biases of exactly those named characters. In particular balancing the marginal mod-4 colors of individual primes is not enough. One needs joint cancellation on the union masks, and the endpoint mode must be measured or bounded separately.

This refines [terminal pooling in half-gap coordinates](https://github.com/eliottcassidy2000/math/blob/749b679b670c2957ba8ac3e8b3d1715c9ca22c13/research/euler-gilbreath-no-hole-terminal-audit-tail.md): the half-gap bits are already dependent even under a proxy with independent biased prime colors, and the extra difference factor collapses a long parity read to the two endpoints. It does not promote an independent-color proxy to a theorem about actual primes.

## Conditioning on both named endpoints

When both endpoint colors are known, the exact minimum **interior** support of a nonconstant character is 2L−1 for k≥2. Discard q₀+q_B from the support formula: odd t has cost Lt+L−1≥2L−1 and even positive t has cost Lt≥2L. The quotient 1+z^(B/2) again attains equality. Under the independent-color proxy the other k−1 bits are within ½ sqrt(2^(k−1)−1) ρ^(2L−1) of uniform on the known-apex slice, for every endpoint conditioning of positive probability. Actual prime colors are not assumed independent. An integer Pascal-mask enumeration checked 25,016 non-apex characters across dyadic n≤64 and k≤12.
