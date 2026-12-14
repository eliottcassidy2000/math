# The exact Fourier exponent with only a log-log penalty

Continue [Gauss's exact three-term contraction](https://github.com/eliottcassidy2000/math/commit/e420f3f8124bd02d2828c265c591c140658c3a2f) and [Euler's quadratic envelope](https://github.com/eliottcassidy2000/abstract-structures/commit/f0c1ae9bc0755fedba4014961a474875b226eeb5). Gauss gives every fixed exponent below β=4/9−√3/(3π)=0.2606681459…. The following reaches that exponent with a polylogarithmic correction rather than a fixed exponent loss.

**Theorem.** Put L=log log x, κ=2β, and R=(log x)^β/L. In any fixed reduced prime progression implying P=1 mod 4, apart from a relative O(L^(−1/5)) fraction of its primes P≤x, simultaneously for all r≡3 mod 4 with 3≤r≤R, the full row count is
    F(P,r) = τ((PX)^2)/(2φ(r)) · (1+O(L^(−1/5))),   X=(P+r)/4.
More generally any fixed denominator power C>3κ/2 in R=(log x)^β/L^C gives a density-one result with some power-log-log saving. This is not a uniform statement over all primes or a pointwise bound on any one prime's least row.

## 1. Retain the exact contraction close to the bottom of the harmonic window

Take Y=exp(B L²), for a sufficiently large absolute constant B, Z=x^(1/(200L)); omit P≤Z and the inputs with q²|X for some prime Y<q≤Z at any inspected row. Counting integers gives relative cost O(R log x·(1/Y+Z/x)) for the latter. Thus each monitored q dividing PX has valuation exactly one. For a normalized centered divisor Fourier coefficient at a nonprincipal χ mod r, the local contraction there is k(χ(q))=|1+2 Re χ(q)|/3. Other factors are bounded by one. Write w=1−k. Weighted even Bonferroni of degree 2 ceil(10L) and [Bombieri–Vinogradov in prime counting form](https://doi.org/10.1112/S0025579300005313) give
    E[ 1_good |Fhat_r(χ)| ] <= exp(−μ_χ) + O((log x)^(-2)),
    μ_χ = sum_{Y<q≤Z} w(χ(q))/(q−1).
Indeed each squarefree d appears once with weight magnitude at most one, and d≤Z^(2 ceil(10L)). All these q exceed r and the fixed progression modulus, so the combined residue class is reduced. The main-term remainder is at most ((1+o(1))L)^(J+1)/(J+1)!, J=2 ceil(10L). The same bound applies to any other pointwise contraction on this window with weights in [0,1]. This is the thinning argument in the two linked notes.

## 2. Only one possible real character needs special handling

Use the classical effective PNT with its exceptional term, and Page's uniqueness theorem; see [(1.4) and the preceding exclusion theorem](https://doi.org/10.1112/tlm3.12030). For all nonprincipal characters ψ of modulus r≤R except possibly the inductions of one primitive real character ξ, partial summation gives
    sum_{Y<q≤Z} ψ(q)/(q−1) = O(1)
uniformly. To see why ξ can be chosen independently of the summation endpoint, in the effective PNT at y≥Y only a zero within O(1/√log y) of 1 can appear as that theorem's exceptional term. If its conductor divides r≤R, it is within the one-exception Page window for conductors ≤R (log R=O(L), while √log Y=√B L; choose B sufficiently large relative to the Page and PNT constants). Multiplying (1.4) by ψ and summing reduced classes costs at most a factor r in its O(y exp(−c√log y)) error. That is harmless on y≥Y: increasing the same B makes r exp(−c√log y)≪exp(−c√log y/2). Removing prime powers and integrating against 1/(y log y) gives the claimed harmonic error. If the exceptional conductor does not divide r there is no exceptional ψ there. For the principal character and the possible exceptional induction, the trivial bound is O(L), and for the principal character the sum is
    L−3 log L+O(1).
These estimates need no lower bound on the exceptional L-value, and no residual modulus is discarded.

## 3. Large orders pay only for a sparse set of power indices

View w as a function of an angle on the circle. Its mean is κ=8/9−2√3/(3π): integrate the two signs of 1+2 cos separately at 2π/3 and 4π/3. Its Fourier coefficients a_j satisfy |a_j|≪(1+|j|)^(-2) by piecewise integration by parts (the function is continuous with finitely many jumps in its first derivative).

Let H=floor(√L). Declare a character special if its order is ≤H or if some χ^j, 1≤j≤H, is the induction of ξ. For every other character, let m>H be its order. The positive indices j for which χ^j is principal are the multiples of m; the indices for which χ^j is the exceptional induction form at most one residue class modulo m, with first positive index >H. Both sets therefore have total Fourier weight O(H^(-2)); e.g. sum_{i≥0}(H+im)^(-2)≪H^(-2). Negative indices obey the same bounds because ξ is real. All other power characters cost only O(1) in the harmonic sum, and Σ|a_j|<∞. Consequently, for nonspecial χ,
    μ_χ >= κ (L−3 log L) − O(1).
The exceptional contribution is O(L/H²)=O(1), rather than the O(L/H) that would result from forgetting the spacing of the offending powers.

## 4. The small census closes the endpoint

For odd r each prime-power factor contributes a cyclic unit group. Thus each equation χ^j=target has at most j^ω(r) solutions. Across r≤R the number of special characters is at most 2HR·H^(max_{r≤R}ω(r)) = exp((3β/2+o(1))L), using max ω(r)≤(1+o(1))log R/log log R from the product of the smallest distinct primes. The quadratic part alone has size R^(1+o(1)).

For the special characters, reuse Euler's quadratic envelope (valid at every valuation). On our shortened window it gives μ_χ≥(5/12)L−O(log L) for nonquadratic χ, and μ_χ≥L/3−O(log L) for quadratic χ. To recall why, its losses are 5/12−Re χ/3−Re χ²/12 and (1−Re χ)/3 respectively; the elementary bound |L(1+1/log Z,ψ)|≪log(2r) bounds each nonprincipal harmonic real part from above by O(log log (2r)), before and after removing the bottom window (which costs O(log L)). Thus the total special contribution is exponentially small in L: 3β/2=0.391002…<5/12, and β<1/3.

The sum of the expected absolute Fourier coefficients on the nonspecial modes is
    O(R² exp(−κ L) L^(3κ)) = O(L^(3κ−2)).
Here 3κ−2≈−0.43599. Markov at threshold L^(-1/5) gives exceptional probability O(L^(-1/5)); the other discarded sets are smaller. Fourier inversion at −1 gives the normalized hit count. For P>Z and the range here PX is a unit mod r; reciprocal pairing is free at −1 because r is odd and ≥3. This produces the asserted unordered count. In fact the same total error bound gives uniform equidistribution of the normalized centered ratios over every unit class in every live row.

**Transferable point.** A real exceptional phase may persist over long intervals, but in the Fourier expansion it only contaminates a sparse arithmetic progression of high power indices unless it appears early. Count the early exceptions as a separate family; do not pay for the whole harmonic tail. The low-order envelope and the exact high-order contraction serve different jobs.
