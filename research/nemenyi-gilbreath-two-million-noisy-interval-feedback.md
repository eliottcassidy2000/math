# Row 161 interval reports: three adaptive attempts after one erasure, six fixed checks after one wrong answer

Use the 2,097,152-gap fixture, its standard bands and parities, start 3, and the inherited ten prime tests. This certifies the **actual** binary row 161 on a final prefix. It does not identify the integer row of an arbitrary competing tape. All indices are zero-based half-open half-gap intervals. No exact gap measures or direct endpoint measures are used.

## One erased report: three attempts, with feedback

Write A=1094424, E=1319933, E′=1319935, C=1319943 and B=1319945. Ask whether [A,C) has sum 1 mod 3.

- If that first report is erased, ask about [A,B) and [E,C).
- If that report arrives and agrees, ask about [E,B). If this second report is erased, ask about [E′,B) instead.

Every question here checks whether the sum is 1 mod 3. Stop with no certificate if any surviving report disagrees. No interval is repeated, and the maximum cost is three attempts. If the first of only two attempts is erased, one interval remains, which the existing single-interval lower bound excludes. So the feedback budget is sharp even against exact sums. The fixed one-erasure budget is four by the [four cross-interval certificate](https://github.com/eliottcassidy2000/math/blob/ed8c50d4ba527e20570aa857e9fcb5ec776bf41f/research/shannon-gilbreath-two-million-optimal-two-interval-bit-certificate.md).

The displacements at A,E,E′ are in {−2,0}, and those at C,B in {0,2}. Each agreeing cross-interval report zeros both displacements. The three alternative pairs of reports therefore either fix all of A,E,C,B or do the same with E′ in place of E. Replaying the 17 hot cones proves that substitution is safe: in each of the 555 bad cylinders, extend by all legal assignments to endpoint blocks not already named by the cylinder. An interval sees only those endpoint blocks, because the full intervening blocks have fixed span. The three endpoint blocks are [1094423,1094425), [1319932,1319936), [1319942,1319947), with 2, 4 and 8 options. The replay gives 2,190 extensions and zero extensions passing either report pair with E, or the alternative pair with E′. The true half-gap sums of the five adaptive questions [A,C), [A,B), [E,C), [E,B), [E′,B) are 1889671, 1889788, 91, 208, 190 respectively.

## One silently wrong report: six distinct fixed interval bits

On the four cuts A,E,C,B use **all six intervals** between distinct cuts, each testing equality with its actual residue. Four cross intervals test residue 1, the two within-type intervals [A,E) and [C,B) test residue 0. Accept the actual seed if and only if at most one bit disagrees.

A wrong target row requires a nonzero displacement at one of the four cuts, since fixing all four is sufficient by the base certificate. The four displacements cannot all be the same residue: the two opposite types have only zero in common modulo 3. The six changed-report bits are precisely the unequal-color edges in the complete graph on the four cuts. A nonconstant coloring has at least three unequal edges. Hence even a wrong report on a bad tape cannot bring it within one bit of the true transcript.

Conversely, the four single-pair witnesses in the linked base certificate have pairwise disjoint ranges of affected cuts: {1094424}, [1319933,1319935], {1319943}, {1319945} (closed integer ranges here). To tolerate one wrong report, each witness's transcript must differ from the actual transcript in at least three places; otherwise their one-error neighborhoods meet. Any interval can earn a distinction for one of these witnesses only by cutting its range at one of its two endpoints. Thus at least 12 endpoint incidences, or six fixed intervals, are necessary even for exact numerical interval reports. This is the fixed budget only, and the finite model does not imply prime adjacency or indefinite Gilbreath renewal.
