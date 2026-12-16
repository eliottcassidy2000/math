# A bounded reflected Gilbreath lift with the exact terminal row 00100

**PROVED for the synthetic isolated flag.** There is an infinite nested reflected lift of the exact integer terminal row (0,0,1,0,0), of height 16, with all earlier odd comparisons increasing. At every reverse depth at most six even padding entries are nonzero. Cap 16 is sharp if the first three values follow the particular four-phase head below. We do not determine the least cap among all reflected heads and do not make a claim about the actual prime-2 wall.

The [height-16 reflected construction with terminal pad 2](gilbreath-reflected-flag-bounded-sixteen-lift.md) supplies the four-phase head. Its terminal row is different from the exact row required in the [two-lineage crop](https://github.com/eliottcassidy2000/abstract-structures/blob/921987409f6517cff17350ca64dcbee64da341ea/abstract-concepts/gilbreath-centered-unit-flag-parity-run-obstruction.md). The new padding below uses a two-column traveling pattern, instead of a Pascal tail, to put that pad at zero.

## Exact construction

Read each row from its original left edge. At reverse depth t, put the first three entries equal to (0,0,1), (1,1,1), (1,2,3), (0,1,3) for t mod 4 equal to 0,1,2,3. Let C_0(t) be the first even padding value, with C_0(0)=0 and C_0(t)/2 equal to (2,1,2,3) at phases 0,1,2,3 for t>0. There are padding columns C_0,…,C_(t+1) at depth t.

For j>=1 use diagonal indices n=t−j+1>=0 and put C_j(t)=2D_j(n). Give each D_j a two-entry prefix followed by a periodic block of length four:

    j       n=0,1       period at n=2,3,4,5
    1       0,1         3,5,5,3
    2       1,4         8,0,8,0
    3       3,4         8,8,8,8
    even>=4 1,4         0,0,0,0
    odd >=5 3,4         0,0,0,0

In particular t=0 has C_0(0)=0 and C_1(0)=0. For j>=1 the padding difference identity becomes

    |D_(j+1)(n)−D_j(n+1)| = D_j(n).

For j=1,2,3 check n=0,1,2,3,4,5 by substitution, and then use periodicity. For j>=4, at n=0 adjacent diagonal columns compare 4 with 1 or 3, producing the opposite choice 3 or 1. At n=1 the two values are 4 and 0, producing 4; at n>=2 both are zero. At j=0 the identity is |2D_1(t)−C_0(t)|=C_0(t−1) for t>=1, again a direct prefix/period check. The first three differences have the stated four-phase head, and the comparison against C_0 rises by the prior third value. All padding differences are even, so the only odd downward drop is the terminal central 1→0. There are at most four nonzero columns among C_0,…,C_3 and at most two among j>=4, since only n=0,1 can be nonzero there.

Exact replay through depth 512 checked every difference and its sign: 133,376 comparisons, maximum height 16.

## Why this head needs cap 16: a binomial run bound

In any even padding expansion, if C_0(t_0),…,C_0(t_0+r) are strictly decreasing, their values force C_r(t_0+r) to equal the binomial sum of that run:

    C_r(t_0+r)=Σ_(i=0)^r binom(r,i) C_0(t_0+i).

Indeed the first column must add rather than subtract at each comparison: if C_0(t)<C_0(t−1), the candidate C_0(t)−C_0(t−1) is negative. The resulting sums are again strictly decreasing over the shortened time window. Induct across columns; the binomial identity follows.

For the displayed four-phase head, the odd third comparison forces the boundary values C_0 to include 6,4,2 at consecutive late depths. The second padding column therefore contains 6+2·4+2=16. This excludes caps 14 and 15 for this head regardless of padding choices, but not for another first-three history. It also explains why retaining the even strip, rather than only the odd suffix, is essential.
