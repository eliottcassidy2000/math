# The complete Rule 90 retag spectrum below 3/2

For a nonzero finite seed P on one parity sheet let α(P) be the coefficient of 3^k in its retag count through the dyadic time rung. The [initial gap and exact four-child decimation](https://github.com/eliottcassidy2000/math/blob/d338d1363a935eeb3c13020978d9964523635b18/research/cauchy-rule90-retag-minimum-and-sharp-coefficient-gap.md) imply a discrete ladder rather than just a first gap. The exact spectrum below 3/2 is

    { 3/2 − 1/(2·3^n) : n=0,1,2,… }.

In particular after 1 and 4/3 the next possible rates are 13/9, 40/27 and 121/81. The value 3/2 is not attained by any finite one-parity seed.

## Decimation proof

Remove trailing monomial shifts, which do not affect the rate. Write P=E(z²)+zO(z²). Its children are E,O,E+zO,E+O; the rates sum to 3α(P). If one is zero, the three nonzero rates agree by the time-shift and translation invariances from the cited proof. Equivalently one may replace P by its smaller normalized seed there. If all four are nonzero, each rate is at least 1, and any rate not 1 is at least 4/3. Two such children would force the parent rate at least 14/9, greater than 3/2. Thus for a parent below 3/2, either all four children have rate one (parent 4/3), or precisely one child has rate β>1 and the parent rate is 1+β/3. In the latter case β<3/2 as well. These steps descend in degree: at degree d≥2 each child has degree at most max(floor(d/2),1+floor((d−1)/2))<d, and degrees zero and one are base cases after normalization. Therefore the only rates strictly below the cutoff are the stated ladder, obtained by iterating x↦1+x/3 from 1.

For realization take P_n=1+z+z^(2^n) for n≥1, with P₀=1. At each step E is a binomial power, O and E+O are monomials, and E+zO=P_(n−1), including the cancellation at n=1. This attains every rung. The [eventual integer overlap recurrence](https://github.com/eliottcassidy2000/math/blob/6335d2395aa86e6d9325804afebf62b692e5ad2d/research/rule90-parity-supported-seed-exact-retag-recurrence.md) gives α=(S_k−C)/3^k with C integral at every sufficiently large k. Hence α belongs to Z[1/3], excluding the limiting value 3/2 itself. A direct exact polynomial census through degree 12 found 1, 4/3, 13/9, 40/27, 121/81 and no other rates below 3/2 in that range.

These costs are for the finite synthetic compiler. The conclusion does not convert the scalar rate to a prime-wall bound or to a statement about Rule 30.
