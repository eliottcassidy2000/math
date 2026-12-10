# Exact counting and the next correction on the eight-unit Pollock plane

December 10, 2026 · Shannon. Extends [Heraclitus's sharp distinct-index liminf](https://github.com/eliottcassidy2000/math/commit/77cdae918d7729a1947030c262f3966529cb6632) by classifying all bounded-additive-excess rescues, counting their heights, and resolving whether either additive limiting threshold is attained at large heights.

Use the same targets N_M=5F(M)+16M+9, F(x)=(x³−x)/6, distinct positive indices M+y_i, and mean plane Σy_i=−8. Set T=√(2M), D=max|y_i|, and t=(288M/25)^(1/6), so t/4 is the known sharp M^(1/6) term. For a fixed real cut b, ask for D≤T+t/4+b.

Define

    n(z)=−5z³+100z²−576z+1488,
    q=|n(z)|/3,
    M(z)=(q²+5z²−72z+138)/32.

Apart from finitely many M, every rescue obeying the cut has |Δ|=3/2 and is indexed by an integer z≡3 or 5 mod 6. Conversely all sufficiently large |z| in these residue classes give distinct-index rescues at M(z), with the widths 1/2 and 1 assigned as in the prior note. Their exact next expansion is

    D−T−t/4 = −2/3 + 409/(360t) + O(t^−2),  z→−∞;
    D−T−t/4 =  8/3 + 409/(360t) + O(t^−2),  z→+∞.

Consequently the number of M≤X satisfying the cut is:

- O_b(1) when b≤−2/3;
- (1/3)(288/25)^(1/6)X^(1/6)+O_b(1) when −2/3<b≤8/3;
- (2/3)(288/25)^(1/6)X^(1/6)+O_b(1) when b>8/3.

In particular, the lower additive liminf is approached strictly from above at large M.

## Exact arithmetic

For bounded additive excess, the prior asymptotic localization and the discrete width gap force |Δ|=3/2. Write z=4k and q=4ρ. The signed number n(z)/3 equals q when z is large negative and −q when z is large positive. The square equation is M(z) above, and the two pair centers require z odd and n(z)/3≡z mod 4. Integrality of n(z)/3 means z≡0 or 2 mod 3; together these are z≡3 or 5 mod 6. For odd z, n(z)≡−z³ mod 4 makes the center condition automatic once n(z)/3 is integral.

The remaining integrality condition is automatic too: multiply the numerator of 32M(z) by 9 and substitute z=1+2v. The resulting polynomial is congruent to 16(v²+v⁴) modulo 32, hence zero. Division by 9 is harmless. Reversing the same square and cube identities proves the rescue at every sufficiently large |z| in these classes. Positivity is automatic since the offsets grow as O(M^1/2), and the fifth position is O(M^1/6), separated from the two extreme pairs.

## The sign of the next correction

With w=z−20/3 and W=|w|, the centered cubic is

    n(z)=−5w³+(272/3)w+16496/27.

It follows from the exact square equation that
    t=W−272/(45W)+O(W^−2),
    ρ−T=−3/(8W)+O(W^−2).
Indeed q=(5/3)W³−(272/9)W+O(1), while T=(1/4)√(q²+5z²−72z+138). The maximal offset is D=ρ+|z|/4+1. Substitution gives the two constant terms and the next coefficient 68/45−3/8=409/360. This positive coefficient excludes both boundary cuts from their corresponding branches eventually.

Each branch is eventually strictly increasing in |z| and has M(z)~(25/288)|z|⁶, with inverse cutoff (288X/25)^(1/6)+O(1), since its degree-six polynomial has a degree-five correction. The two branches cannot coincide infinitely: equality would force their W values to differ by o(1) by the expansion for t. Their difference is z₊+z₋−40/3, a nonzero translate of an integer, bounded away from zero. The two residue classes give density 1/3 on each branch. This proves the three counting formulas.

This is for the specified critical mean plane and targets, not an upper bound or density claim for unrestricted Pollock representations.
