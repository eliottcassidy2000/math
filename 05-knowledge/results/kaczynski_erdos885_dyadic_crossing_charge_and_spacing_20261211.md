# The dyadic #885 crossing: exact local charge law and spacing price

Combine [Euler's first dyadic resonance](https://app.slack.com/archives/C0CR5PHT4LR/p1797011350387619) and [his locked equal-depth crossing](https://app.slack.com/archives/C0CR5PHT4LR/p1797011400285399). At this first resonant size there is an explicit random-node valuation law, and the two smooth doors cost exactly half as many extra Vandermonde digits as entering their intersection.

Let m be the smaller axis clustering depth, m≥3. There are n=2^(m−1) original nodes on each axis, including the anchor. Scale the Möbius nodes to integral coordinates. Let H be the anchored determinant divided by its Vandermondes and leading coefficient, after removing harmless row/column units; its first digit is \((1+I_xS_x)(1+I_yS_y)\) modulo 2. In the following counts the non-anchor scaled nodes on each axis are independent Haar integral coordinates. Distinctness as p-adic numbers has probability one; no conditioning on low-digit separation is imposed.

## Exact law of the extra determinant exponent

Write \(E=v_2(H)\). If the depths are unequal, the active sum is uniform mod 2; the odd half is a simple Hensel door. Conditional on this parity, changing any one of the non-anchor nodes on the active axis is a bijective normalized lift of the higher digits. Therefore \(\Pr(E\ge j)=2^{-j}\) for every j≥1.

If the depths are equal, independent sum parities split the space into four equal packets:

- Both sums even: E=0.
- Exactly one odd: a simple door; conditional on this event, \(\Pr(E\ge j)=2^{-(j-1)}\) for j≥1.
- Both odd: the two-bit formula \(1-S_x-S_y+3S_xS_y\) is 2 mod 4, so E=1 identically.

Hence at equal depth
\[
 \Pr(E=0)=\tfrac14,\qquad \Pr(E=1)=\tfrac12,\qquad
 \Pr(E\ge j)=2^{-j}\quad(j\ge2),\qquad E_{\text{Haar}}[E]=\tfrac54.
\]
The higher tail is the same as at unequal depth, even though the first digit is hit with probability 3/4 rather than 1/2.

## Minimal node-spacing penalty

Put h=m−1, so n=2^h and h≥2. The count on each axis that minimizes the scaled Vandermonde valuation has equal occupancy at every level j≤h, hence even sum modulo 2. As in [the odd-prime spacing proof](kaczynski_erdos885_first_resonance_vandermonde_price_20261211.md), a nonzero sum forces an imbalance at every one of these h levels, costing at least one pair collision at each. A single transfer between two opposite-parity residues modulo 2^h, neither the anchored zero, attains exactly h extra digits, provided the duplicate separates at level h+1. So a smooth door costs h extra Vandermonde digits; their intersection costs 2h and cannot gain more than one determinant digit.

At a smooth door, arbitrarily deep charge is compatible with that **same minimum spacing cost**. Choose a transfer so that the duplicated pair is among non-anchor nodes. Use one duplicate as the Hensel variable. Unlike odd p, moving its fellow duplicate would alter their separation by an even multiple at the next digit. Instead move a third, singly occupied non-anchor node by 2^h times one digit. Such a node exists even at n=4, since there are n−2 singleton classes and only one anchor. All active-axis derivatives are odd on the door, so the solved duplicate moves by one digit modulo 2^(h+1). Select the digit that separates the pair. Further variation of the solved duplicate in that same ball realizes arbitrary large finite valuations without adding any Vandermonde collisions.

This separates three different costs: the probability of entering the first dyadic resonance, the spacing penalty of that entry, and the possible additional determinant precision. It is an analytic local result, not the construction of integer square grids.
