# The three floor sums, divisor balance, and the signed cube walls

19 December 2026. The [September floor-reciprocity note](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/arithmetic_braids2_20260917_floor_reciprocity.md) already contains the all-modulus floor identities. The new increments here are the weighted divisor-balance lift and the signed-permutation boundary count in all dimensions.

## One antipodal average and one complemented area

For m≥2 let C be the cubic floor sum, P the double product floor sum, and H the inverse cube-root floor sum in the question with m in place of p. Set K=(m−1)(m−2), d_3=#{1≤i<m:m|i³}, and z_2=#{1≤i,j<m:m|ij}. Then

    C = (m−2)(m−1)(m+1)/4 + d_3/2,
    P = (m−2)(m−1)^2/4 + z_2/2,
    H = (3m−5)(m−2)(m−1)/4 + d_3/2.

Pair residues by i↔m−i in C and by j↔m−j in P. A nonzero pair has total residue m; a zero pair contributes zero. This applies even if the cube map is not a permutation (e.g. mod 7), and even to fixed half-residues when m is even. Subtract total residual mass from total numerator/m. For H exchange the two axes: the level i is counted for k≥ceil(i³/m). Since K=floor((m−1)³/m), this gives C+H=(m−1)K+d_3. Equality points are exactly the shared wall. Hence the cubic and inverse identities with no correction are squarefree laws; the product identity with no correction is a prime law. Direct integer checks for 2≤m≤90 reproduced all three.

## Lift the F=U+S divisor marks instead of treating them as equal-area tiles

Use the [archived marked divisor balance](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/trijection_reset_20261020/arithmetic.md): F is the number of proper nontrivial divisors, U the number of prime ones, S the number of squarefree ones. The equality is a tagged-copy balance, with unweighted profile p, p³ or p²qr (distinct primes in the last case). It does not count physical cells.

For a row with gcd(i,m)=d, the available gcd classes e of zero partners satisfy m|de. The class has φ(m/d) rows and each has d−1 positive zero partners, so its exact physical weight is

    w(d) = φ(m/d)(d−1)
         = m(1−1/d) product_(ell | m/d, ell prime)(1−1/ell).

Thus the divisor complement gives the *threshold* m/d for partners, while the same row is weighted by its multiplicity. For proper d|e with d<e the first factor increases strictly and the product only loses factors <1. Hence w(d)<w(e). At p³ the tagged match p→p² strictly raises the weight by (p−1)². At p²qr all three archived matches ell→p·lcm(p,ell) raise it strictly. Consequently the unweighted two shores cannot have equal total physical weight under any weight-preserving re-pairing. The squarefree shore plus a tagged weighted copy of the prime shore undercounts P's defect; its surviving rows need the new weights.

The cubic axis picks out those gcd-types d with m|d³. At p³ it picks p and p², but the square diagonal m|d² sees only p². At p²qr both axes select the same gcd-type pqr, which is squarefree and is on neither of the three nonsquarefree image tiles. At a prime neither axis is nonempty. These are forward statements for the given exponent profiles.

## From the 1/8 wedge to a 1/48 chamber

For odd m let h=(m−1)/2. Sign changes and coordinate permutations reduce a nonzero r-tuple of residues to a unique ordered word 1≤x_1≤...≤x_r≤h. Keep only zero-product tuples. In the square, if d_2=#{1≤i<m:m|i²}, then the strict wedge has (z_2−2d_2)/8 zeros and its diagonal has d_2/2, because the orbit sizes are 8 and 4.

In the signed cube let T be the number of ordered positive-residue triples with m|ijk and R the number of ordered pairs with m|i²j. The three chamber strata have exact counts

    all distinct:      (T−6R+8d_3)/48,
    exactly two equal: (R−2d_3)/4,
    all equal:         d_3/2.

This is literal area bookkeeping: orbit sizes are 48,24,8. For the marked equation i²j, exactly-two and all-equal orbits each contribute four ordered sign choices, and each all-equal orbit gives two cubic roots. Hence the all-equal wall count is exactly the half-unit correction in both cubic floor sums. The first two chamber strata cannot be inferred from the cubic wall alone.

Examples (all distinct, exactly two equal, all equal): m=7 gives (0,0,0); squarefree 15 gives (9,4,0); 27 gives (31,21,4); 315=3²·5·7 gives (41349,807,1). The last unfolded count 2,004,128 was also checked by direct ordered enumeration. This is the higher-dimensional analogue of the [signed eighth wedge](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/paired_tilings_multiplication_wedge_20261209/README.md), not a new Collatz orbit.

More generally for a permutation cycle partition λ of r, let z_λ=product_j j^(m_j)m_j!, where m_j is the number of parts j, and let Z_λ count ordered nonzero residues (u_1,...,u_l) with m|product u_i^(λ_i). Then the chamber count is

    sum_(λ partition of r) Z_λ / (2^l z_λ).

After folding signs, a permutation-fixed word is constant on each cycle. Choosing one positive representative per opposite pair divides the cycle count by 2^l (odd m is essential); Burnside on the coordinate permutations gives the formula. At r=3 it is T/48+R/8+d_3/6. More generally, for even m the sign-fixed input m/2 must be marked separately; the three original floor identities already include it without needing an orbit formula.
