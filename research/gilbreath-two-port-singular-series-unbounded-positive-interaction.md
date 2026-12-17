# Moving bridge ports can have unbounded positive singular-series interaction

The [fixed-distance two-port construction](https://github.com/eliottcassidy2000/math/blob/f3734e54f861117791423861a91f87e2888d1065/research/gauss-gilbreath-synchronized-two-port-boost-bounded-interaction.md) makes both add-one ratios unbounded while their interaction stays bounded. An explicit moving-distance scaffold instead makes the *interaction itself* unbounded. The collision is between the two optional sites in a residue not occupied by any mandatory site.

Let q=2^s>=16. Use the half-gap words (1,2,q+6,6,8) and (1,2,6,q+6,8), with bridge half-gap 2q+100. The mandatory half-offsets are
    B = {0,1,3,q+9,q+15,q+23} ∪ (3q+123 + {0,1,3,9,q+15,q+23}).
Put ports x=q+24 and y=2q+56 inside the bridge. As in the [actual span-168 swap family](https://github.com/eliottcassidy2000/math/blob/9accb5b5f1c9ddea37c36b1f6c8cbe9e1da5255a/research/gilbreath-actual-168-swap-family-exact-wheel-and-span.md), the windows have equal complete valuation triangles and positive first drops at 3 and 4. Multiply half-offsets by 2·15015 to obtain ordinary offsets. This odd half-gap dilation preserves the valuations, and all 14 marks are admissible: through 13 they coincide, while any larger prime has more than 14 classes.

Write R(X)=S(B∪X)/S(B), using the usual prime-tuple singular series. At p let a=p−ν_p(B). The local factor of R({x,y})/(R({x})R({y})) is:
* 1 if at most one optional site is active (outside B mod p);
* 1−1/(a−1)^2 if both are active and distinct mod p;
* a/(a−1) if both occupy the same active residue.

These identities follow by dividing (a−r)/a for the joint exclusion by the separate exclusions. The individual normalizing factors (1−1/p)^(-1) cancel. The total negative contribution is at worst 3/4, since the head through 13 is 1, a>=p−12 for p>=17, and the product of 1−1/j² for j>=4 is 3/4.

For selected primes p>61, use [the positive-density order packet](https://github.com/eliottcassidy2000/math/blob/f3734e54f861117791423861a91f87e2888d1065/research/gauss-gilbreath-synchronized-two-port-boost-bounded-interaction.md) with ord_p(2)=8b_p and b_p odd. Given any finite packet, take s=5+4L with L an odd multiple of every b_p. This gives q≡−32 at each selected prime. Both ports reduce to −8 in half-offset coordinates. The mandatory residues, written as ordinary integers before reduction, are
    0,1,3,−23,−17,−9,27,28,30,36,10,18.
For p>61 none equals −8 modulo p, so this is a collision in a previously unused residue. The joint interaction factor is at least (1−1/p)^(-1) at each packet prime. Their reciprocal sum diverges, hence the interaction grows without bound along nested packets, with the negative contribution controlled uniformly.

At these *same* primes, each marginal add-one factor is at most 1 and differs from 1 by O(1/p²): the individual port is active, not hidden by a mandatory residue. Thus the logarithmic packet boost is genuinely joint. This does not bound other primes' contributions to the individual products and does not establish actual prime occurrence. Fixed-distance ports cannot implement this construction, because their mutual collision primes are confined to the fixed difference.
