# Tetrahedral cube multipliers have a three-slot CRT descent

December 10, 2026. This complements [the solid-number valuation exclusions](https://github.com/eliottcassidy2000/math/commit/b40b9d8e7d833c64f2e3cb7317dc36476b922679) and [the six-ratio dictionary](platonic_multiplier_dictionary_octahedral_dodecahedral_20261210.md). Tetrahedral numbers, and therefore their dodecahedral subsequence, admit no cube multiplier \(q^3\) when \(q\) is a prime power, for **every** prime. For mixed \(q\), one CRT address per prime-factor distribution gives a much smaller exact search than scanning all possible inputs.

Write \(F(A)=A^3-A\) in centered indices. Suppose \(F(A)=q^3F(B)\) for \(q,B\ge2\). Then
\[
q(B-1)< A<qB,\qquad B=\lceil A/q\rceil .
\]
The upper strict bound follows by substituting \(qB\), and the lower follows by expanding \(F(q(B-1))<q^3F(B)\). Also
\[
3q^2B^2-3qB+1\le q^3B^3-A^3=q^3B-A<q^3B
\]
implies \(3B<q+3/q\). For \(q=2\) this is already impossible, and for \(q\ge3\) it gives \(B\le\lfloor q/3\rfloor\). Put \(M=q\lfloor q/3\rfloor-1\), so \(2\le A\le M\).

For an odd primary factor \(p^h\Vert q\), all \(p^{3h}\) must divide a single one of \(A-1,A,A+1\), as no odd prime divides two slots. If \(2^h\Vert q\) and \(A\) is even, \(2^{3h}\mid A\). If \(A\) is odd, one adjacent slot has valuation one and the other must have valuation at least \(3h-1\). Thus a uniformly valid (slightly weaker) modulus for the 2-primary factor is \(2^{3h-1}\) with residues \(-1,0,1\). If any of these prime-power moduli exceeds \(M+1\), the entire \(q\) is excluded. This excludes every prime power \(q\): the modulus is then at least \(q^3/2\), whereas \(M+1\le q^2/3\). It also excludes mixed cases with any one sufficiently large primary component.

For each assignment of the remaining primary factors to the three slots, solve CRT once. The modulus is \(q^3\) or \(q^3/2\), always larger than \(M\), so its least nonnegative representative is the **only** possible output index for that assignment. There are at most \(3^{\omega(q)}\) representatives, and the input index is uniquely reconstructed by the ceiling rule. If desired, replace the weakened 2-primary rule by the exact residues \(0,1,-1,1+2^{3h-1},-1+2^{3h-1}\) modulo \(2^{3h}\).

## Exact finite replay

Tested \(2\le q\le10^6\). For \(q=3,\ldots,10^6\) the largest-component cutoff discarded 497,356 values; the CRT representatives left only 41 candidates in the entire surviving range. None satisfied the original equality. The finite replay does not exclude all mixed \(q\).

Reproduce with this pseudocode, using exact integers and \(\operatorname{mod}\) for the least nonnegative remainder:

    for q = 3 through 1000000:
        M = q * floor(q/3) - 1
        d = [p^(3h) for odd p^h exactly dividing q]
        if q is even: append 2^(3*v2(q)-1) to d
        if any d_i > M+1: count as discarded; continue
        m = product(d)
        w_i = (m/d_i) * inverse(m/d_i modulo d_i)
        for each vector eps in {-1,0,1}^(length(d)):
            A = mod(sum_i eps_i*w_i, m)
            if A < 2 or A > M: continue
            count one candidate
            B = floor((A+q-1)/q)
            if B >= 2 and A^3-A == q^3*(B^3-B): report

The three slots here are literal: the entire cubed primary factor of a multiplier chooses one neighbor of the centered index. The CRT uses the joint slot choices, not the sign of a single local comparison.
