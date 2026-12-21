# Two more retention steps for the shared Gilbreath wheel

For a common public wheel phase across a fraction alpha of the balanced synthetic [inner-product tapes](erdos-gilbreath-one-bit-apex-inner-product-budget.md), let E(alpha) be the leading exponent of the least dilation, per private packet. Extending [the three-quarter threshold](euclid-gilbreath-shared-phase-three-quarter-threshold.md) gives the first four steps:

    alpha range             E(alpha)
    (3/4,1]                 145/12
    (9/16,3/4]               95/8
    (1/2,9/16]               35/3
    (3/8,1/2]                10

The next step at alpha=3/8 is not addressed here. Only modular admissibility is asserted.

## Separating exceptional packets to leading order

A common phase leaves exactly the product of (1−|F_j|/4) of the tapes, where F_j is the forbidden type set in packet j. For fixed positive alpha there are O_alpha(1) exceptional packets and hence O_alpha(1) possible sites in all of them. A prime in the union-forced list which is not scaled has to charge a residue represented entirely by these sites. If p>n and the chosen residue is represented by two different sites, it divides an explicit nonzero difference of size O(n). Each such difference has at most one prime divisor >n for n sufficiently large. All such multiple-site primes cost only O_alpha(log n) in log dilation. The remaining unscaled primes, up to o(n) in log-cost, are exactly those that can be charged a unique offset at one of the named exceptional packets. For p≤n coprime to 30 the anchor progression is compulsory regardless. Thus a finite union of linear lane-gap tests gives the leading objective for any fixed collection of F_j.

In (1/2,9/16] there are at most two singleton forbidden sets. The previous rare-offset table says all affordable primes belong to classes 11 and 19 mod30 in the same band (40/3)n<p<15n; together their maximum log weight is (5/12)n+o(n). Use two packets near 4n/9 and 8n/9, forbidding type 01 at each. The first pays for class 19 with offset 7 and the second pays for class 11 with offset 7. The remaining fraction is (3/4)^2. Subtracting 5/12 from 145/12 gives 35/3.

In (3/8,1/2] one may instead forbid **two types in one packet**, or use at most three singleton forbidden sets (which cannot save more than the same two bands). A doubled forbidden set and an additional singleton have retained fraction exactly 3/8, outside this range. For a doubled set the exact maximal savings are below. Number input types 00,01,10,11 as 0,1,2,3 and use their four-bit mask:

    mask            3        5        6        9        10       12
    maximal saving  5/24     5/24     5/12     25/24    25/12     5/24

Mask 10 forbids types 01 and 11. Choose packet j≈2n/3 and charge prime classes 1 and 29 for 10n<p<(40/3)n, and classes 11 and 19 for 10n<p<15n. The relevant unique offsets are respectively 15,23,15,15. Their total log weight is 25n/12+o(n); every other forced prime is scaled. The retained fraction is 1/2. Hence 145/12−25/12=10.

## Finite upper-bound certificate for the six masks

The following is a reproducible exact specification for the table, with all steps rational. Let y=30j/n and t=p/n. Use the same offsets, padded subset, start t_o, and full-union cutoff T_r as in the previous note. The type masks in the sorted nineteen offset order are

    offsets  0  1  3  5  6  7  8 10 11 12 13 15 16 18 20 21 23 25 28
    masks   15 12  7  9  4  2 13 11  5  2 15 10  5 15 10  5 10 15 15

(These follow by summing successive half gaps in the four packet types.) For each tested mask M, keep offsets with mask A satisfying A & M = A. For each such offset and residue class r, form a region on 0<y<30, 1<t<T_r by subtracting all other lane intervals [(t_z−t_o+30h)t,(t_z−t_o+30h)t+30w_z], h=−2,...,2, with w_z=4/3 if padded, 1 otherwise. The lane o itself does not contribute another copy for t>1 from its data part; its padding tail, when present, can only matter for t≤4/3. All nonempty regions obtained by the sweep are at t≥8, so no self-tail overlaps arise there.

To compute each region, sort all rational t coordinates where endpoint lines cross one another or cross y=0,30, and add the two t boundaries. At the mediant of each consecutive pair, order the endpoint lines and keep the intervals not covered by any other lane. This produces finitely many pieces of the form u<t<v, a t+b<y<c t+d. For each mask take the union over its offsets within each class. Collect y=0,30; the heights of piece endpoints; and the heights of intersections between any two boundary lines within each class. Between consecutive collected heights, each class's length in t is affine in y, so maximize the sum of lengths by checking the endpoints. Divide by eight. The vertical slice for mask 10 at its maximizing y=20 has lengths (10/3,0,5,0,0,5,0,10/3) in class order 1,7,11,13,17,19,23,29. The other five maxima are attained respectively at y=80/3,40/3,40/3,20,40/3 for masks 3,5,6,9,12. Endpoint rounding has the same bounded-transition cost as in the previous note. The minimization does not need to assume particular correlations between the rare prime classes.
