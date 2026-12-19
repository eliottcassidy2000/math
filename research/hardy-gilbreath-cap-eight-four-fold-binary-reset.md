# Prime gap cap eight gives a sharp four-fold binary reset

Extend [Littlewood's extremal cone exclusion](https://github.com/eliottcassidy2000/math/blob/8204e64c2230458b9fe6e8bbd5622baf29a3615e/research/littlewood-gilbreath-extreme-driver-cones-prime-wheel.md). For any finite consecutive prime window beginning above 5 with ordinary gaps <=8, form the row of half-gaps and iterate adjacent absolute differences. The **fourth difference row is binary**, so all further rows are exactly Pascal XOR (staggered Rule 90), with no sign or carry register. Four is optimal.

## Proof

Mod 3 excludes the value 3 at depth one: it needs the raw half-gaps 1 and 4 in either order, whose two steps are equal and nonzero mod 3, exhausting three vertex residues. Hence row one lies in [0,2]. If a value 2 occurs at raw depth d>=2, the extremal inverse step forces its entire row-one cone to be 0 or 2. Indeed a value 2 of |x-y| fixes one pair to 0 and 2; additional values 0 force equality and values 2 force exchange. Iteration gives the endpoint cone. Since its row-one values are even, the underlying raw cone has constant parity.

If the raw cone uses only 2 and 4, the mod-3 steps have opposite residues and cannot repeat, so those half-gaps alternate. Its first row is constant 2, dying immediately on the next difference. Otherwise the raw cone uses only 1 and 3. Mod 3 permits at most one 1: every 3 preserves the current residue, and taking a second identical nonzero step would hit zero. The cone must contain exactly one 1, since a constant raw row dies. On that two-letter cone, all differences are twice Pascal XOR. Thus 2 occurs iff the sole 1 is at a position j with odd binomial coefficient C(d,j) (zero indexed).

At d=4 only j=0 and j=4 qualify. Both leave four consecutive raw 3's, i.e. the five prime vertices of a gap-six progression. These hit all residues mod 5 and cannot occur above 5. So row four is binary, and absolute differences of binary values equal XOR forever. More explicitly the k-th subsequent row is the XOR of the row-four entries at the named odd-binomial positions for k.

## Sharpness and replay

The consecutive primes 47,53,59,61,67 give half-gaps (3,3,1,3), and their third difference is 2. This uses a true prime window, not just wheel admissibility. A sieve through 1,000,000 checked all consecutive five-prime windows with one gap two and three gaps six above 5: 160 such windows, with the short gap realized at every position. Earliest witness by short-gap position j=0,1,2,3 respectively: 3299, 593, 47, 251 (starting primes). None of this requires an unproved uniform prime-run assumption.

This is a bounded-window result. Actual prime gaps need not stay <=8, and the window excludes the prime-2 boundary. It does not prove Gilbreath. In contrast to [the Rule 126 one-impulse comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/f47df076cdde664aed3e11e8d9703e36d448942f/abstract-concepts/rule126-dyadic-four-contact-obstruction-prime-gap-counterexample.md), the binary row here remains an arbitrary multi-impulse input; the identity concerns the integer update, not which late parity patterns occur.
