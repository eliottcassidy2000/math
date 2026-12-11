# The marked honeycomb clearance detour: a complete winding and gcd formula

The unequal-stretch routing reduction in the [discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796993952860609) turns the row-aligned linear area coefficient into (2n−1+D)/√3, with n=r+s and D the detour around a single missing arc. [The marked −1 example](https://github.com/eliottcassidy2000/math/blob/ee5192f881a1ca905fa975eca4a4bbbb3718b5cd/05-knowledge/results/kaczynski_honeycomb_clearance_exact_linear_detour_family_20261211.md) suggested distinguishing genuine winding from modular displacement. The formulas below solve that detour for all r,s≥2. The area consequence is local to the specified row-aligned registry, not a global packing theorem.

Translate the deleted arc to 0→p, where p=r+1. Write Q=−r=1−p for the other step, g=gcd(n,p), m=n/g, and c=[−Q(p/g)^{-1}]_m, with least nonnegative residues. There are two sharply different cases.

## Unit marked step: a lift cannot cross zero downwards

For g=1, relabel by multiplication by −p^{-1}. The marked move becomes −1, forbidden precisely at residue zero, and the other move is +c, with 1≤c<n. Then

    D = min_{1≤k≤c} ((c+1) ceil((kn−1)/c) − (kn−1)).

Start an integer lift at zero. A −1 move cannot leave zero downwards, so the lift stays nonnegative. Its target is kn−1 for k≥1. At prescribed winding k, a up moves and b down moves satisfy ac−b=kn−1. The minimum count uses a=ceil((kn−1)/c) and b=ac−(kn−1)<c. These counts are realizable: take the first +c, use all b down moves there (they start at strictly positive integers below n), then take the remaining up moves. Replacing k by k+c adds n to the cost, so only the displayed range matters. A one-winding assumption is false: n=7,r=4 yields c=5 and the three-winding route of length 4, beating the one-winding route of length 6.

## Nonunit marked step: park in a different coset

For g>1,

    D = min_{1≤t≤m} (g t + [c t+1]_m).

The Q moves change the residue modulo g by one, whereas the marked moves leave it fixed. Every path to p needs a positive multiple a=g t of Q moves: zero such moves is impossible because the marked move is forbidden at the source. With b marked moves the endpoint equation is g t Q + b p ≡ p (mod n), i.e. b≡ct+1 (mod m). Each admissible minimum count can be realized by taking one Q move, all b marked moves while in the nonzero coset modulo g, then the remaining Q moves. Reducing t by m preserves the residue and decreases cost, giving the finite range. If the two move types coincide modulo n in the unit case, the unmarked copy is still available, as the formula also records.

## Same unmarked graph, different linear price

For r=n−2 the normalized steps are +2 and −1. The one-winding route is optimal, of length (n−1)/2 for odd n and n/2+1 for even n. For the swapped ordered registry r=2, s=n−2 and n≥16, the detour is exactly 6. Indeed the word (−2,+3),(−2,+3),+3,−2 attains 3 in six moves without using the missing arc. A word of at most five moves has net displacement in [−10,15], so detecting residue 3 requires reaching the integer 3 (n≥16). The counts 3a−2b=3 with a,b≥0 are (1,0) and then (3,3) or larger; the first uses the deleted move. Thus the sharp slopes of the two row-aligned registries differ by an order-n term, even though exchanging the two stretched honeycomb families preserves the unmarked graph. As n→∞ their ratio tends to 5/4. This is a concrete reason not to discard the directional mark in a dictionary of the geometry.

Independent replay: a directed BFS with only the first marked arc removed agreed with both formulas for all 30,628 ordered pairs r,s≥2, r+s≤250.
