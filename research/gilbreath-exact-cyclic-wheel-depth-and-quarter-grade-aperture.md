# Exact cyclic wheel depth and quarter-grade aperture

This strengthens the [growing derivative wheel](https://github.com/eliottcassidy2000/math/blob/8bb3129e2522a85919be7091fc2be1784a9b9267/research/gilbreath-odd-grade-aperture-growing-ternary-wheel.md) and applies the [signed local hole costs](https://github.com/eliottcassidy2000/math/blob/35de8edb444bf8156351f5f1c84885a07ce0a52e/research/gilbreath-ternary-depth-wheel-all-moduli-and-exact-hole-cost.md).

## Exact universal depth

Let p be prime, m=p^a with a≥1, e=(p−1)m/p. If P(z) is divisible by (z−1)^r over Z[z], then its signed coefficient totals in every residue mod m are divisible by p^s whenever

    r ≥ m+(s−1)e,  s≥1.

This threshold is exact for unrestricted integer P. Work over Z[t] modulo (1+t)^m−1, with t=z−1. The monomial bases 1,z,…,z^(m−1) and 1,t,…,t^(m−1) differ by an integral unit triangular matrix. Give c t^j weight e v_p(c)+j. In the reduction of t^m the coefficient of t^j has valuation a−v_p(j) for 0<j<m: use binom(m,j)=(m/j)binom(m−1,j−1), with the latter factor a unit by (1+t)^(m−1) modulo p. There is exactly one term of weight m, at j=m/p. Terms with valuation one and larger j have weight >m; the terms of valuation at least two also have weight >m since 2e≥m. Reduction of higher powers never lowers weight and has exactly one weight-preserving path: replace the current degree n by n−e and multiply by an element of valuation one. Other paths keep strictly greater weight. For r=m+(s−1)e−1, this path ends at degree m−1 with valuation s−1; it cannot cancel. At or above the threshold all normal-form coefficients have valuation ≥s. Multiplication by any Q preserves divisibility in the quotient. This proves the claim in both coordinate systems.

In particular the signed-count wheel is mod 3^a already at grade 3^a, with no derivative interpolation. It is sharp at the level of unrestricted integer coefficient lists, not a sharpness claim for alternating ±1 masks.

## Width on the power-of-three grades

Let r=m=3^a with a≥3, S=3^((m−1)/2), B=2^m+2S. Consider an alternating signed switch, with 2^m selected slots in an enclosing consecutive interval of N slots, (z−1)^m dividing P and quotient value at 1 coprime to 3. Then:

    N ≥ B + (m−3)/4   if a is odd,
    N ≥ B + (m−5)/4   if a is even.

These floors are attained in the relaxation consisting of the alternating sign capacities, exact selected size, the three coarse net totals of minimal phase, and signed-count divisibility mod 3 in every fine residue mod m. They are not constructions satisfying the full moment equations.

To prove it normalize the signs to (−1)^j within the interval. At the primitive cube root ω the valuation at 1−ω of P(ω) is m. If d_i denotes the selected signed total in coarse residue i mod 3, the three d_i sum to zero and (d_0−d_2)+(d_1−d_2)ω lies in 3^k(1−ω) with k=(m−1)/2. After division by 3^k the two coefficients sum to zero mod 3, which, together with the original sum zero, makes all three d_i multiples of S. The minimal nonzero phase is S(e_p−e_n) for p≠n. Every other phase needs at least 4S−3 holes, because the full interval coarse totals have absolute value ≤1. Also N<B−3 is impossible by the same argument for the minimal phase.

Write N=B+j. Since 2^(3^a)≡−1 mod 3^a (raise 2≡−1 mod 3 to successive cubes and use the binomial formula), B≡m−1 mod 2m. Each full block of 2m cancels fine totals. For 1≤j≤m+1 the remaining nonzero fine totals are the signs at c=j−1,…,m−1. Let d=m−j+1 be their count. Write d=6v+w. Read backwards: the extra residues have signs and coarse indices (+,2),(−,1),(+,0),(−,2),(+,1),(−,0). The maximum number of matching-sign fine classes in the positive and negative coarse sheets together, over distinct sheet choices, is 2v+min(w,2). Each class has far more than three slots, and S/3 exceeds the number of fine classes. Thus the exact hole cost of the relaxed minimum is

    2S + d − 2(2v+min(w,2)).

Indeed each nonzero fine class initially costs one hole to zero out. On each sign sheet every unit of target three adds three to that cost except the first matching unit in each matching-sign class, which saves two. All required units fit: each fine class has at least floor((N/m−2)/2) sites of each sign, and each sheet has m/3 fine classes. More explicitly the capacity in each sheet after rounding down to multiples of three exceeds N/6−2m, which is greater than S for m≥27. The zero sheet uses the baseline.

For −3≤j≤0 there are at least m−4 nonzero fine totals; the two chosen sheets together have at most d/3+2 matching sites, by the same period-six sign read on the unwrapped initial segment. This gives extra hole cost at least d/3−4>0, excluding those j. For j≥1, d−2(2v+min(w,2))−j is nonincreasing in j. For m=24t+3 its first nonpositive value is zero at j=6t; for m=24t+9 it is zero at j=6t+1. This proves both widths and relaxed attainment (at equality there are exactly N−2^m holes). The first three added costs are 6, 19, 60.

## Reuse

The marked cyclotomic clock suggested working in a single integral cyclic module, rather than testing roots independently. Guarded Ferrers addresses suggested retaining sheet signs rather than compressing them to hole totals. Rooted tournament contact recovery suggested checking the full coordinate vector before counting read cost. The local Project 03 different and Project 04 real cutoff both motivate keeping the loss prior to rounding; the degree cutoff in this note is instead computed by the explicit binomial reduction. A cyclic residue screen is not a test on all actual prime gaps. Euler's cubic generator and the wheel are compatible in a fixed fine class via odd dilation by its modulus; the resulting cubic payment is multiplied by the square of that modulus, so it does not repair the prime-primary direction for free.
