# A six-per-record degree budget for the paired Mordell shift

Keep exactly the four-slot binary construction of the [two-track torsion bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5a6104da427c131828a5325f267343f004cc9440/sources/mordell-zero-height-torsion-two-track-twelve.md). Its uniform atom bound drops from 3/(2m) to **3/(4m)** for m four-slot groups. Thus for U nontorsion tests, V nonreal torsion tests and W tests at ±1 the degree becomes

    4U + 4 ceil(3V/2) + 2W + 2 ≤ 4U + 6V + 2W + 4.

All nonconstant coefficients still lie in {0,1}. This is a selector improvement for the [source's homogeneous shift and coefficient-height ledger](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/27f503132a1e1376bd250e5b37119efe12c8e033/Edition/P/Arithmetic/N/NumberFieldCurveHeightStatementsPart2.lean#L18-L56), not a Lean rebuild or a revision to the final arithmetic height bound. As before the constant c is chosen independently for t=0.

## The binomial bound

Let B_k=binom(2k,k)/4^k. Then B_k²≤1/(3k+1): the ratio B_(k+1)²/B_k² equals ((2k+1)/(2k+2))², and comparison with (3k+1)/(3k+4) reduces by cross-multiplication to k≥0. For the mass function P_n of a binomial(n,1/2), max P_n=B_ceil(n/2) and ∑P_n²=B_n. Hence

    ∑ P_n³ ≤ B_ceil(n/2) B_n.

The cubic bound lets the third phase help, rather than conditioning away the entire phase in the cube-root case.

## Uniform two-track atoms

Write b for a nonreal root of unity, q=b⁴, and S=∑_(i<m)(ε_i+bη_i)q^i with independent fair bits. Let d=ord(q) and r=φ(d) when q is nonreal. We show max Pr(S=s)≤3/(4m).

**Real q:** aggregate the two independent real directions 1 and b; complement coins if q=−1. The atom bound is B_ceil(m/2)²≤1/(3ceil(m/2)+1)≤2/(3m).

**Nonreal q and b outside Q(q):** the two track distributions multiply because Q(q) and bQ(q) have zero intersection. For a single track when m≥r, condition on all but either the first r independent coins, or their r disjoint residue classes of exponents modulo d. The squared two-track bound is at most min(4^(−r),(d/m)^r), whose product with m is at most 4d/4^r. When r≥4, d≤2r² gives at most 1/2. When r=2 the orders are 3,4,6. Group powers up to sign by complementing the bit attached to a negative direction; the effective residue period is at most three, so replace d by at most three in this bound. Now 4d_eff/16≤3/4. For m<r, first-coin independence on both tracks gives m·4^(-m)≤1/4.

**Nonreal q and b in Q(q):** as in the two-track source, d is odd and b=±q^h with h a unit mod d. Complement the shifted track if the sign is negative.

- If d=3, let A,B,C count all coins in the three directions. Since 1+q+q²=0, each atom prescribes A−C and B−C. Its probability is a sum of products of three translated masses. By Hölder this is bounded by the geometric mean of the three cubic masses. For m=3k the three counts have 2k coins, giving m/√((3k+1)(6k+1))<3/4. For m=3k+2 each has at least 2k+1 coins, giving m/√((3k+4)(6k+4))<3/4. For m=3k+1 each has at least 2k coins, giving √((3k+1)/(6k+1))≤3/4 for k≥2. At m=1 the two coins are independent directions, so m·maxatom=1/4. At m=4 the counts are 3,3,2; each cubic-mass bound is at most 3/16, so the desired bound is 4·3/16=3/4.
- If d=5, each of the five directions has at least 2k coins for k=floor(m/5). Select four independent directions and condition on the fifth. For k≥1 the atom is at most (3k+1)^(−2), so m·maxatom≤(5k+4)/(3k+1)²≤9/16. For m<5, the first m powers are independent on the first track, and m·2^(−m)≤1/2.
- If d≥7, conditioning on the entire second track gives m·maxatom≤4d/2^r when m≥r, and otherwise m·2^(−m)≤1/2. For r=6,8,10 the maxima of odd d are respectively 9,15,11; these are the finite checks φ(d)=r and d≤2r². For r≥12, 8r²/2^r≤9/32. Thus this case is below 3/4.

The finite totient assertions follow by counting units for odd d≤200. The bound d≤2φ(d)² follows directly on multiplying the factors p^(e−2)(p−1)² for p^e exactly dividing d: all are at least one except the factor 1/2 at 2¹.

## Selector

Keep the source's first even prefix for ±1, then use m=ceil(3V/2) four-slot groups. Each group chooses one even exponent out of its two and one odd exponent out of its two, so the middle block is fixed at both ±1. At a nonreal torsion branch, subtract a constant and factor out a nonzero common factor to obtain S. Its V forbidden tests have total failure probability at most 1/2 (zero when V=0). Conditional on the middle block, the last random even monomial has 2U+1 choices; powers are distinct at nontorsion, so total remaining failure probability is at most U/(2U+1)<1/2. The union bound gives one successful homogeneous shift, provided the degree fits a−1. The earlier [deterministic prefix selector](./mordell-zero-height-linear-shift-and-torsion-split.md) still costs only U off small torsion and identifies its exact collision classes; the new estimate concerns the unconditional mixed construction without a common order multiple.
